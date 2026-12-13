"""Synthetic recovery conditional on four reported nights, independent of survey yield."""
import numpy as np
import pandas as pd
from sky import DATA,SYSTEM,AS,C,EQ2ECL,norm,vec,unit,basis,observer,tdb,lonlat,drift
from tracks import reflex
from triples import Link
from fourth import path

def generate(n,seed):
    rng=np.random.default_rng(seed)
    r=rng.choice([40.,60.,80.,110.,160.],n)
    inc=rng.uniform(0,70,n)
    node=rng.uniform(0,360,n)
    # Select epochs near opposition, repeated with realistic date variation.
    base=58382.+node*365.25/360.
    offsets=np.array([-5.,-2.,0.,1.])[None]*365.25+rng.uniform(-48,48,(n,4))
    utc=base[:,None]+offsets
    code=np.full(n*4,'W84')
    axis=vec(node,np.zeros(n))
    tangent=np.cross([0.,0.,1.],axis)*np.cos(np.deg2rad(inc))[:,None]
    tangent[:,2]=np.sin(np.deg2rad(inc))
    v=(tangent*rng.uniform(.9,1.1,(n,1))+axis*rng.uniform(-.13,.13,(n,1)))*np.sqrt(SYSTEM/r)[:,None]
    states=np.column_stack([axis*r[:,None]@EQ2ECL,v@EQ2ECL])
    measurements=[]
    for dt in [-1./24,0.,1./24]:
        t=(utc+dt).ravel()
        obs=observer(t,code,True).reshape(n,4,3)
        tt=tdb(t).reshape(n,4)-base[:,None]
        x=drift(states[:,None,:],tt)
        for _ in range(3): x=drift(states[:,None,:],tt-norm(x-obs)/C)
        u=unit(x-obs).reshape(-1,3)
        measurements.append(unit(u+rng.normal(0,.14/AS,u.shape)))
    central=unit(np.mean(measurements,axis=0))
    rate=np.einsum('nij,nj->ni',basis(central)[:,:2],measurements[2]-measurements[0])*AS/2
    residual=basis(central)[:,:2]@(np.stack(measurements,axis=2)*AS)
    residual-=rate[:,:,None]*np.arange(-1,2)
    rms=np.sqrt(np.mean(np.sum(residual*residual,axis=1),axis=1))
    ra,dec=lonlat(central)
    return pd.DataFrame(dict(obj=np.repeat(np.arange(n),4),r=np.repeat(r,4),mjd=utc.ravel(),ra=ra,dec=dec,code=code,
                vx=rate[:,0],vy=rate[:,1],hours=2.,mag=np.repeat(5.+10*np.log10(r),4)+rng.normal(0,.18,n*4),
                lever=2**.5,rms=rms,speed=norm(rate))),r

def run(n=2000,seed=143):
    df,r=generate(n,seed)
    df=reflex(df)
    df=df[(df.signif>2.8)&(df.rms<.4)].reset_index(drop=True)
    q=Link(df)
    count=np.zeros((n,3),int)
    for i,a in df.groupby('obj'):
        if len(a)<4:continue
        count[i,0]=1
        # Isolate each synthetic system. Fixed detections and no contaminants
        # measure numerical recovery, not efficiency in a crowded sky.
        for j in a.index[1:-1]:
            def local(_):
                return a.index[a.index!=j].to_numpy()
            q.pairs=local
            for hit in q.search(j):
                count[i,1]=1
                k=next(iter(set(a.index)-{hit['i'],j,hit['k']}))
                state=np.array([hit[t] for t in ['x','y','z','vx','vy','vz']])
                d=path(state,hit['epoch'],np.array([q.t[k]]),q.o[k:k+1])[0]
                if norm(d-q.u[k])*AS<5:count[i,2]=1
    out=pd.DataFrame(count,columns=['selected','seed','fourth'])
    out['range']=r
    print(out.groupby('range').agg(n=('range','size'),selected=('selected','sum'),triple=('seed','sum'),fourth=('fourth','sum')))
    out.to_csv(DATA/'injections.csv',index=False)
if __name__=='__main__': run()
