"""Pigeon-to-fish transfer of a dimensionless relative motion hypothesis."""
import argparse
from pathlib import Path
import io
import json
import re
import zipfile

import numpy as np
import pandas as pd

from arena import fish
from fine_fetch import zen
from tracks import unit, displacement

OUT=Path('results')
BASE=['a','b','cos_a','speed_change']
ALIGN=BASE+['attract','align','front_attract','front_align']
SPECS={'zero':[],'local':BASE,'social':ALIGN,'sweep':ALIGN+['L'],
       'front_sweep':ALIGN+['L','front_L'],'speed':ALIGN+['relative_speed'],
       'raw':ALIGN+['bearing_change','front_change']}
INDEX=['pair','flight','animal']


def pigeon_paths():
    """Only use exact reciprocal identifiers and release numbers."""
    path=zen.file('pigeons')
    if zen.md5(path)!=zen.FILES['pigeons'][2]:
        raise ValueError('Wrong archive')
    rx=r'GPS_tracks/Site([12])/[^/]+/([A-Z]\d+)([A-Z]\d+)_(\d+)\.csv'
    with zipfile.ZipFile(path) as z:
        members={}
        for f in z.infolist():
            if 'paired_releases' not in f.filename or f.file_size>10_000_000:
                continue
            m=re.fullmatch(rx,f.filename)
            if not m:
                continue
            site,i,j,n=m.groups()
            key=site,i,j,int(n)
            if key in members:
                raise ValueError('Duplicate release code')
            members[key]=f
        pairs={}
        for (site,i,j,n),f in sorted(members.items()):
            reciprocal=site,j,i,n
            if i>=j or reciprocal not in members:
                continue
            group=pairs.setdefault((site,i,j),len(pairs))
            tracks=[]
            for src in (f,members[reciprocal]):
                d=pd.read_csv(io.BytesIO(z.read(src)),skipinitialspace=True)
                d['t']=pd.to_datetime(d.Date+' '+d.Time,format='mixed',utc=True,errors='coerce')
                d=d.dropna(subset=['t','Longitude','Latitude']).sort_values('t').drop_duplicates('t')
                tracks.append(d.set_index('t')[['Longitude','Latitude']])
            # A missing observation of the partner in the future should never
            # determine the presence of a forecast case for the focal animal.
            t=tracks[0].index.union(tracks[1].index).sort_values()
            if len(t)<5:
                continue
            xy=np.deg2rad(np.stack([d.reindex(t).to_numpy(float) for d in tracks],axis=1))
            origin=xy[np.isfinite(xy).all(axis=2)][0]
            yield 'site'+site,group,n,t.as_unit('us').astype('int64').to_numpy()/1e6,displacement(origin,xy)


def samples(t,x,step,focal):
    """Synchronous observation grid, with no interpolation or future neighbor input."""
    want=t[:,None]+np.arange(-3,2)*step
    k=np.minimum(np.searchsorted(t,want),len(t)-1)
    k=k[(t[k]==want).all(axis=1)]
    if not len(k):
        return
    focal_points=x[k,focal]
    own=np.diff(focal_points,axis=1)
    a0,b0,u,y=own.T
    i,j=k[:,2],k[:,3]
    rel=x[j]-x[j,focal,None]
    v_all=x[j]-x[i]
    mask=(abs(rel)>0)&(abs(v_all)>0)&np.isfinite(rel)&np.isfinite(v_all)
    mask[:,focal]=False
    near=np.argmin(np.where(mask,abs(rel),np.inf),axis=1)
    ok=mask.any(axis=1)&(abs(own)>0).all(axis=1)&np.isfinite(own).all(axis=1)
    if not ok.any():
        return
    a0,b0,u,y=own[ok].T
    h=near[ok]
    r=x[i[ok],h]-x[i[ok],focal]
    R=x[j[ok],h]-x[j[ok],focal]
    v=v_all[ok,h]
    assert np.allclose(R-r,v-u,atol=1e-8)
    s=abs(u)
    turn=unit(u)*np.conj(unit(b0))
    front=(unit(R)*np.conj(unit(u))).real
    attract=(unit(R)*np.conj(unit(u))).imag
    align=(unit(v)*np.conj(unit(u))).imag
    change=(unit(R)*np.conj(unit(r))).imag
    L=2*(R*r.conj()).imag/(abs(r)**2+abs(R)**2+s**2+abs(v)**2)
    assert np.max(abs(L))<=1+1e-12
    return pd.DataFrame(dict(a=turn.imag,b=(unit(b0)*np.conj(unit(a0))).imag,
            cos_a=turn.imag*turn.real,speed_change=turn.imag*(s-abs(b0))/(s+abs(b0)),
            attract=attract,align=align,front_attract=front*attract,front_align=front*align,
            L=L,front_L=front*L,relative_speed=align*(abs(v)-s)/(abs(v)+s),
            bearing_change=change,front_change=front*change,
            distance=2*abs(R)/(s+abs(v)),y=(unit(y)*np.conj(unit(u))).imag))


def assemble():
    tables={}
    for site,pair,n,t,x in pigeon_paths():
        for sec in (1,2):
            for i in (0,1):
                d=samples(t,x,sec,i)
                if d is not None:
                    tables.setdefault((site,sec),[]).append(d.assign(pair=pair,flight=n,animal=i))
    return {key:pd.concat(vals,ignore_index=True) for key,vals in tables.items()}


def fish_table(sec):
    t,xy=fish()
    step=int(50*sec)
    # Start at frame zero and score one disjoint step at a time per animal.
    keep=t%step==0
    x=xy[keep,:,0]+1j*xy[keep,:,1]
    tables=[]
    for i in range(x.shape[1]):
        d=samples(t[keep],x,step,i)
        if d is not None:
            tables.append(d.assign(pair=0,flight=0,animal=i))
    return pd.concat(tables,ignore_index=True)


def train(d):
    w=1/d.groupby(INDEX).y.transform('size')
    for keys in [['pair','flight'],['pair']]:
        w=w/w.groupby([d[k] for k in keys]).transform('sum')
    w=(w/w.sum()).values
    coefs={}
    for name,cols in SPECS.items():
        X=d[cols].to_numpy()
        p=np.linalg.solve(X.T@(w[:,None]*X)+.0001*np.eye(len(cols)),X.T@(w*d.y.values))
        coefs[name]=p.tolist()
    return coefs


def score(d,coefs,source,sec,gate):
    q=d[INDEX].copy()
    for name,cols in SPECS.items():
        p=np.clip(d[cols].to_numpy()@np.asarray(coefs[name]),-1,1)
        q[name]=(p-d.y.values)**2
    z=q.groupby(INDEX)
    a=z[list(SPECS)].mean()
    a['n']=z.size()
    b=a.reset_index().assign(source=source,seconds=sec,gate=gate)
    flights=a[list(SPECS)].groupby(level=[0,1]).mean()
    pairs=flights.groupby(level=0).mean()
    main=pairs.mean().to_dict()
    overall=dict(source=source,seconds=sec,gate=gate,pairs=len(pairs),flights=len(flights),n=len(d),**main)
    for name in ('sweep','front_sweep','speed','raw'):
        overall[name+'_gain']=main['social']-main[name]
        overall[name+'_wins']=int((pairs[name]<pairs.social).sum())
    return b,overall


def run(birds_only=False):
    tables=assemble()
    if not birds_only:
        for sec in (1,2,.2,.5):
            tables['tetra',sec]=fish_table(sec)
    records,rows=[],[]
    beta={}
    for gate in ('near','all'):
        data={k:d[d.distance<=6] if gate=='near' else d for k,d in tables.items()}
        beta[gate]=train(data['site1',1])
        for (source,sec),d in data.items():
            a,b=score(d,beta[gate],source,sec,gate)
            records.append(a)
            rows.append(b)
    OUT.mkdir(exist_ok=True)
    (OUT/'social_coefficients.json').write_text(json.dumps(beta,indent=2)+'\n')
    pd.concat(records).to_csv(OUT/'social_losses.csv',index=False,float_format='%.10g')
    d=pd.DataFrame(rows)
    d.to_csv(OUT/'social_stats.csv',index=False,float_format='%.10g')
    print(d[['source','gate','seconds','pairs','flights','n','zero','local','social','sweep_gain',
             'front_sweep_gain','speed_gain','raw_gain']].round(7).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--birds-only',action='store_true')
    run(p.parse_args().birds_only)
