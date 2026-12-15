"""Search ZTF observations with no nearby catalog match recorded by ALeRCE."""
import argparse,time,json
import requests
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from ztf_tracks import root
from ztf_sweep import fields
from ztf_clean import fetch
from ztf_sparse import trial,fitall,build
from ztf_extra import match,build as compile_predict
from ztf_follow import trial as solve
from sky import AS,vec

output=root/'unmatched'
columns=['tile','trial','n','span','r','q','H','rms','worst','dV','valid','hold','ids']


def select(x):
    d=x.copy().sort_values(['mjd','ra','candid']).drop_duplicates('candid').reset_index(drop=True)
    d['V']=d.magpsf+d.fid.map({1:-.43,2:.32,3:.55})
    d['id']='C'+d.candid.astype(str)
    d['dr']=d['dt']=0.
    assert d.V.notna().all() and d.id.is_unique and not d.ssdistnr.between(0.,2.).any()
    # Retain all eligible rows for the fifth-date test, but remove
    # recurring detections and near-reference blends from initial seeds.
    ij=cKDTree(vec(d.ra,d.dec)).query_pairs(1.4/AS,output_type='ndarray')
    rm=np.unique(ij[abs(d.mjd.values[ij[:,0]]-d.mjd.values[ij[:,1]])>1.])
    q=d.drop(index=rm)
    return d,q[(q.distnr<0)|(q.distnr>1.)].reset_index(drop=True)


def recover(i,a,d,q,work):
    """Rewrite seed indices to point into the complete table before matching."""
    lookup=pd.Index(d.id).get_indexer(q.id)
    assert min(lookup)>=0
    a=a.copy()
    keys=['i','j','k','l']
    a[keys]=lookup[a[keys].values]
    ids=a[keys].values
    a['ids']=[' '.join(group) for group in d.id.to_numpy()[ids]]
    a['scatter']=np.ptp(d.V.to_numpy()[ids],axis=1)
    return a[a.scatter<=1.35].sort_values('rms2').reset_index(drop=True)


def refits(i,a,d,h):
    if not len(h):return pd.DataFrame(columns=columns)
    tab=d.set_index('id')
    rows=[]
    for e in h[(h.control==0)&(h.sep<2.5)].itertuples():
        r=a.iloc[e.trial].copy()
        r['trial']=e.trial
        r['other']=e.id
        try:record=solve(r,tab)
        except (ValueError,np.linalg.LinAlgError) as exc:
            record=dict(trial=e.trial,ids=r.ids+' '+e.id,error=str(exc)[:80])
        rows.append(dict(tile=i,**record))
    return pd.DataFrame(rows).reindex(columns=columns+['error'])


def scan(i,src,f,fp,work,gap=10.,span=1300.):
    started=time.monotonic()
    d,q=select(src)
    center=fields()[i]
    w=work/f'{i:03d}'
    w.mkdir(exist_ok=True,parents=True)
    print('start',i,len(d),len(q),flush=True)
    if not 4<=len(q)<=40000:raise ValueError('seed count outside limits')
    z,n=trial(f,q,center[:2],w/'trial.part',gap,span)
    b=fitall(q,z,center[:2])
    a=recover(i,b,d,q,w) if len(b) else b
    stats=dict(tile=i,ra=center[0],dec=center[1],radius=center[2],rows=len(src),unique=len(d),
               kept=len(q),pairs=int(n[1]),quads=int(n[5]),three=len(z),orbits=len(b),
               colors=len(a),tests=0,matched=0,physical=0,passing=0)
    hits=[0]*9
    if len(a):
        h,c=match(fp,d,a,center,w)
        stats['tests']=int(c[1])
        if len(h):hits=h[h.sep<2.5].groupby('control').size().reindex(range(9),fill_value=0).tolist()
        r=refits(i,a,d,h)
        stats['matched']=len(r)
        if len(r):
            ok=(r.rms<.3)&(r.q>8)&(r.dV<=1.35)
            stats['physical']=int(sum(ok))
            stats['passing']=int(sum(ok&(r.hold<1.)))
            print(r[r.rms<.30][['tile','trial','r','H','rms','hold','dV']].head(6).round(3).to_string(index=False),flush=True)
            r.to_csv(w/'refits.csv',index=False)
            ids=set(' '.join(r.ids).split())
            d[d.id.isin(ids)].to_csv(w/'members.csv',index=False)
        h.to_csv(w/'hits.csv',index=False)
        a.to_csv(w/'seeds.csv.gz',index=False)
    stats['hits']=hits
    tmp=w/'stats.tmp'
    tmp.write_text(json.dumps(stats))
    tmp.replace(w/'stats.json')
    print('result',i,'paths',len(a),'hits',hits,'passed',stats['passing'],'elapsed',round(time.monotonic()-started,1),flush=True)


def run(start,stop,maxmb,delay):
    f=build(output)
    fp=compile_predict(output)
    last=0.
    errors=0
    for i in range(start,min(stop,len(fields()))):
        if (root/'stop').exists() or (output/'stop').exists():break
        if (output/f'{i:03d}'/'stats.json').exists():continue
        if sum(p.stat().st_size for p in root.rglob('*') if p.is_file())>maxmb*1.e6:break
        time.sleep(max(0,last+delay-time.monotonic()))
        if (root/'stop').exists() or (output/'stop').exists():break
        try:
            d=fetch(*fields()[i])
            last=time.monotonic()
            scan(i,d,f,fp,output)
            errors=0
        except (ValueError,RuntimeError,requests.RequestException) as exc:
            print('field failed',i,str(exc)[:170],flush=True)
            if isinstance(exc,requests.HTTPError) and exc.response.status_code in [401,403,429]:break
            errors+=1
            if errors>=3:break
            last=time.monotonic()+50*errors


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--start',type=int,default=6)
    cli.add_argument('--stop',type=int,default=24)
    cli.add_argument('--maxmb',type=int,default=500)
    cli.add_argument('--delay',type=float,default=52.)
    a=cli.parse_args()
    run(a.start,a.stop,a.maxmb,max(35.,a.delay))
