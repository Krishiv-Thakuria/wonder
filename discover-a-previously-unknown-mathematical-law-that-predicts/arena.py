"""Apply the original frozen GPS heading models to optical tracks."""
from pathlib import Path
import sys
import json

import numpy as np
import pandas as pd

from tracks import RADIUS,Track
from design import features
from predictors import predict
from arena_fetch import FILES,zen

TAXA={'CC':'Cylindrotheca closterium','HA':'Halamphora sp.','NO':'Nitzschia ovalis',
      'PL':'Pleurosigma sp.','SR':'Seminavis robusta','shoal':'Hyphessobrycon herbertaxelrodi'}
MODELS=['isotropic','crw','hmm','local','field','strong','stack']


def checked(key):
    path=zen.file(key)
    if zen.md5(path)!=FILES[key][2]:
        raise ValueError('Wrong file '+key)
    return path


def fish():
    # One row per frame with alternating x and y coordinates.
    d=pd.read_csv(checked('shoal'))
    names=[s.strip() for s in d.columns]
    assert names[0].lower().startswith('time')
    assert len(names)==33 and all(c.startswith('X') and y=='Y'+c[1:]
                                 for c,y in zip(names[1::2],names[2::2]))
    t=d.iloc[:,0].to_numpy(float)
    assert np.all(np.diff(t)>0)
    x=d.iloc[:,1:].to_numpy(float).reshape(len(d),16,2)
    return t,x


def sources(key):
    if key=='shoal':
        t,x=fish()
        for i in range(16):
            yield i,t,x[:,i]
    else:
        d=pd.read_csv(checked(key))
        for i,(_,g) in enumerate(d.groupby('trackID',sort=True)):
            g=g.dropna(subset=['time']).sort_values('time').drop_duplicates('time')
            yield i,g.time.to_numpy(float),g[['x','y']].to_numpy(float)


def track(key,idx,t,x,factor):
    # Subsample on the time grid before dropping missing positions.
    use=((t-t[0])%factor==0)&np.isfinite(x).all(axis=1)
    if use.sum()<90:
        return
    y=x[use]
    coords=(y-y[0])*.05/RADIUS
    if abs(coords).max()>.001:
        raise ValueError('Outside local patch')
    m=dict(id=key,cluster=key,species=TAXA[key],group='optical')
    return Track(m,idx,t[use]/(50 if key=='shoal' else 1),coords)


def run(key,beta):
    rows=[]
    factors=[50,10,25,100,200,400] if key=='shoal' else [1,2,4,8,16]
    for idx,t,x in sources(key):
        for factor in factors:
            tr=track(key,idx,t,x,factor)
            if tr is None:
                continue
            d=features(tr,hmm=True)
            if d is None:
                continue
            p=predict(d,beta,clock=False)
            row=dict(key=key,taxon=TAXA[key],index=idx,factor=factor,n=len(d),persistence=d.crw.iat[0])
            row.update({m:np.mean(abs(d.y.values-p[m])**2) for m in MODELS})
            rows.append(row)
    return rows


def report(tag,keys,beta):
    out=Path('results')
    out.mkdir(exist_ok=True)
    rows=[]
    for k in keys:
        rows.extend(run(k,beta))
        print(k,len(rows),'cumulative track/interval rows',flush=True)
    d=pd.DataFrame(rows)
    d.to_csv(out/f'optical_{tag}.csv',index=False,float_format='%.10g')
    a=d.groupby(['key','factor'])
    q=a[['persistence',*MODELS]].mean()
    q['n']=a.n.sum()
    q['tracks']=a.size()
    for label,ref,m in [('field_gain','local','field'),('stack_gain','strong','stack')]:
        q[label]=q[ref]-q[m]
        q[label+'_wins']=(d[ref]>d[m]).groupby([d.key,d.factor]).sum()
    q.to_csv(out/f'optical_{tag}_stats.csv',float_format='%.10g')
    print(q[['tracks','n','persistence','field_gain','stack_gain']].round(5).to_string(),flush=True)


if __name__=='__main__':
    beta=json.loads(Path('coefficients.json').read_text())
    for tag in sys.argv[1:] or ('cells','fish'):
        report(tag,['shoal'] if tag=='fish' else list(TAXA)[:-1],beta)
