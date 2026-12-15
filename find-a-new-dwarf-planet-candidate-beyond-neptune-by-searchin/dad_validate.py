"""Reconstruct every visit, refit all measured positions and predict unused visits."""
import argparse,time,subprocess
from pathlib import Path
from dad_tracks import base,sample
from dad_links import cols,ROOT
from all_fourth import catalog
from quick import Rapid
from sky import AS,vec,norm,basis,observer,tdb,rows,DATA,elements,stations
import numpy as np,pandas as pd


def packets(w,s,ids,external=None):
    obs=rows()
    ix=np.load(DATA/'fink'/'obsid.npy')
    d=sample()
    g=d.groupby('key').indices
    tab={}
    records=[]
    for i in sorted(ids):
        p=s.iloc[i]
        if external is not None and i in external:
            b=external[i]
        elif pd.isna(p.start):
            q=d.iloc[g[p.key]]
            b=[('D'+str(j),r.mjd,r.ra,r.dec,'W84',r.mag,p['name']) for j,r in q.iterrows()]
        else:
            a=ix[int(p.start):int(p.start)+int(p.n)]
            b=[('I'+str(j),r['mjd'],r['ra'],r['dec'],r['code'].decode(),r['mag'],r['name'].decode().strip()) for j,r in zip(a,obs[a])]
        assert len(b)>0 and abs(np.mean([r[1] for r in b])-p.mjd)<.04
        tab[i]=np.arange(len(records),len(records)+len(b))
        records.extend(b)
    m=pd.DataFrame(records,columns=['id','mjd','ra','dec','code','mag','name'])
    m.to_csv(w/'measured.csv.gz',index=False)
    return tab,m


def matrices(d):
    u=vec(d.ra,d.dec)
    site=d.code.values.astype('S3')
    a=np.column_stack([tdb(d.mjd.to_numpy()),observer(d.mjd.to_numpy(),site),u,basis(u)[:,:2].reshape(-1,6)])
    return np.ascontiguousarray(a),1./np.where(d.code.isin(['W84','F51','F52','X05','T09','568']),.18,.30)


def integrate(w,a,s,tag,external=None):
    fast=Rapid(10.,tag)
    triplets=a[['i','j','k']].to_numpy()
    tab,m=packets(w,s,np.unique(triplets),external)
    print('observations',len(m),'seeds',len(a),flush=True)
    mat,weights=matrices(m)
    mag=s.mag.to_numpy()[triplets]
    states=np.ascontiguousarray(a[cols].to_numpy(dtype=float))
    hits=[]
    start=time.monotonic()
    for j,(state,epoch) in enumerate(zip(states,a.epoch)):
        if j%5000==0:
            print('refit',j,'retained',len(hits),'seconds',round(time.monotonic()-start,1),flush=True)
            if (ROOT/'halt').exists() or (base/'stop').exists():return
        idx=np.concatenate([tab[k] for k in triplets[j]])
        try:
            x,res=fast.fit(state,epoch,mat[idx],len(idx),weights[idx])
            rms=np.sqrt(np.mean(res**2))
            if not (rms<.50 and max(res)<1.40):continue
            e=elements(x)
            if not (e['a']>0 and e['q']>8 and e['r']>29):continue
            h=np.median(mag[j])-10*np.log10(e['r'])
            if h>6.85:continue
            hits.append(dict(seed=j,epoch=epoch,n=len(idx),rms=rms,worst=max(res),H=h,ids=' '.join(m.id.values[idx]),
                       **e,**dict(zip(cols,x))))
        except (ValueError,np.linalg.LinAlgError,FloatingPointError,OverflowError):continue
    if not hits:
        print('no fits')
        return
    z=pd.DataFrame(hits)
    z.to_csv(w/'accepted.csv.gz',index=False)
    print('fits',len(z),'q>25',sum(z.q>25),'H<5',sum(z.H<5),flush=True)
    return z


def extend(w,z,a,s):
    t=s.mjd.values[a[['i','j','k']].values[z.seed]]
    np.column_stack([z[cols+['epoch']].values,t]).astype('f8').tofile(w/'states.bin')
    binary=w/'all'
    subprocess.run(['c++','-std=c++17','-O3','all_fourth.cpp','-o',binary],check=True)
    subprocess.run([binary,catalog(),w/'states.bin',w/'extra.csv','8.0'],check=True)
    d=pd.read_csv(w/'extra.csv')
    print('extra positions',len(d),'orbits',d.seed.nunique(),'under 1 arcsec',sum(d.sep<1),flush=True)
    if not len(d):return
    v=rows()[d.row.to_numpy()]
    d['name']=[k.decode().strip() for k in v['name']]
    d['code']=[k.decode() for k in v['code']]
    for col in ('ra','dec','mjd','mag'):d[col]=v[col]
    d.to_csv(w/'details.csv',index=False)
    print(d.sort_values('sep').head(10).round(4).to_string(index=False))


def run(gap,wait,focus=False):
    w=base/(('focus' if focus else 'links')+str(gap))
    end=time.monotonic()+60*wait
    while not (w/'links.csv.gz').exists() and time.monotonic()<end:
        if (ROOT/'halt').exists() or (base/'stop').exists():return
        time.sleep(30)
    if not (w/'links.csv.gz').exists():return
    time.sleep(2)
    s=pd.read_csv(w/'sample.csv.gz',dtype={'name':str,'code':str},low_memory=False)
    a=pd.read_csv(w/'links.csv.gz')
    if not len(a):return
    z=integrate(w,a,s,'dad'+w.name)
    if z is not None:extend(w,z,a,s)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--gap',type=int,default=140)
    p.add_argument('--wait',type=int,default=0)
    p.add_argument('--focus',action='store_true')
    args=p.parse_args()
    run(args.gap,args.wait,args.focus)
