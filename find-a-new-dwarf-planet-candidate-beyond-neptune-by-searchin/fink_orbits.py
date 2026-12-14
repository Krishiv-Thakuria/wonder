"""Profile Fink single-season arcs and predict additional alert locations."""
import time,argparse
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from fink_search import ROOT,output,json,cones
from sky import DATA,AS,dtype,vec,basis,observer,tdb,norm,unit,drift,C,elements
from anchors import Arc
from known import Catalog

def obs(d):
    a=np.zeros(len(d),dtype=dtype)
    for col in ['ra','dec','mjd','mag']:
        a[col]=d[col].values
    a['code']=b'X05'
    a['band']=d.band.values.astype('S1')
    return a

def project(st,epoch,epochs,obspos):
    dt=tdb(epochs)-epoch
    delta=drift(st,dt)-obspos
    for _ in range(3):delta=drift(st,dt-norm(delta)/C)-obspos
    return unit(delta)

def run(dest,cat):
    info=json.loads((dest/'stats.json').read_text())
    hits=[]
    if not info['triples']:
        (dest/'profiles.csv').write_text('i,j,k,rms\n')
        return
    d=pd.read_csv(dest/'alerts.csv')
    start=time.monotonic()
    t,ix=np.unique(d.mjd.to_numpy(),return_inverse=True)
    O=observer(t,'X05')
    u=vec(d.ra.values,d.dec.values)
    lookup=cKDTree(u)
    body={}
    raw=obs(d)
    dd=pd.read_csv(dest/'triples.csv')
    if len(dd)>20000:raise ValueError('excessive trials')
    for p in dd.itertuples():
        ids=np.array([p.i,p.j,p.k])
        ar=Arc(raw[ids])
        x=ar.grid(nr=280,nv=11)
        if x is None:continue
        st,loss,rms,low,high=x
        if rms>.24:continue
        r=norm(st[:3])
        mag=np.median(d.V.values[ids])
        H=mag-5*np.log10(r*norm(st[:3]-ar.o[1]))
        if H>8.:continue
        pred=project(st,ar.epoch,t,O)
        close=lookup.query_ball_point(pred,2.5/AS)
        more=[]
        for j,sub in enumerate(close):
            for i in sub:
                if ix[i]!=j or i in ids or abs(d.V.values[i]-mag)>1.35:continue
                sep=norm(pred[j]-u[i])*AS
                more.append((i,float(sep)))
        ep=ix[p.j]
        if ep not in body:
            body[ep]=cKDTree(cat.approx(float(tdb(t[ep])),O[ep]))
        sep,index=body[ep].query(u[p.j])
        hits.append(dict(i=p.i,j=p.j,k=p.k,epoch=ar.epoch,rms=rms,low=low,high=high,r=r,
                         H=H,V=mag,ra=d.ra[p.j],dec=d.dec[p.j],match=cat.name[index],distance=sep*AS,
                         n_extra=len(more),extra=json.dumps(more),span=np.ptp(ar.t),
                         **dict(zip(['x','y','z','vx','vy','vz'],st))))
    print(time.ctime(),dest.name,'trials',len(dd),'arcs',len(hits),'support',
          sum(z['n_extra']>0 for z in hits),'bright',sum(z['H']<6.5 for z in hits),
          'catalog within 10',sum(z['distance']<10 for z in hits),
          'seconds',round(time.monotonic()-start,2),flush=True)
    if hits:pd.DataFrame(hits).to_csv(dest/'profiles.csv',index=False)
    else:(dest/'profiles.csv').write_text('i,j,k,rms\n')

def watch(wait):
    end=time.monotonic()+wait
    cat=Catalog()
    failed=set()
    while True:
        for p in sorted(ROOT.glob('cone*/stats.json')):
            dest=p.parent
            if dest in failed or (dest/'profiles.csv').exists():continue
            try:run(dest,cat)
            except Exception as e:
                print('skipping',dest.name,repr(e)[:150],flush=True)
                failed.add(dest)
        if time.monotonic()>=end:break
        time.sleep(35)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--wait',type=int,default=0)
    watch(p.parse_args().wait)
