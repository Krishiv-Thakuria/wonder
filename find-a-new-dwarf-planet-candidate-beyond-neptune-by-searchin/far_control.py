"""Sensitivity of the long-range seed search on artificial multi-year arcs."""
import time,argparse
import numpy as np,pandas as pd
from far import LongRange,compile_filter,screen
from sky import DATA,tdb,observer,AS,unit,vec,basis,SYSTEM,norm,C,drift,EQ2ECL,lonlat

def generate(number,seed):
    rng=np.random.default_rng(seed)
    r=np.repeat([150.,225.,350.,550.,900.,1600.],number)
    n=len(r)
    t0=rng.uniform(54000.,56600.,n)
    t1=t0-rng.uniform(160,4200,n)
    t2=t0+rng.uniform(160,4200,n)
    # The fourth visit is never used to select an orbit.
    t=np.column_stack([t1,t0,t2,t2+rng.uniform(150,540,n)])
    code=rng.choice(['W84','T14','568','705','F51','T09','X05'],size=t.shape)
    o=observer(t.ravel(),code.ravel(),True).reshape(n,4,3)
    epochs=tdb(t)
    p=unit(rng.normal(size=(n,3)))
    e=unit(np.cross(EQ2ECL[2],p))
    angle=rng.uniform(-np.pi/3,np.pi/3,n)
    tangent=e*np.cos(angle[:,None])+unit(np.cross(p,e))*np.sin(angle[:,None])
    vt=rng.uniform(.55,1.18,n)
    vr=rng.uniform(-.65,.65,n)
    vel=(tangent*vt[:,None]+p*vr[:,None])*np.sqrt(SYSTEM/r)[:,None]
    st=np.column_stack([p*r[:,None],vel])
    dt=epochs-epochs[:,1:2]
    def direction(obs,delta):
        tau=delta-r[:,None]/C
        for _ in range(3):
            x=drift(st[:,None,:],tau)-obs
            tau=delta-norm(x)/C
        return unit(x)
    u=direction(o,dt)
    sky=basis(u)[:,:,:2]
    off=1/48
    def relative(h):
        obs=observer(t.ravel()+h,code.ravel(),True).reshape(n,4,3)
        return direction(obs,dt+h)
    vel=np.einsum('nijk,nik->nij',sky,relative(off)-relative(-off))*AS
    position_sigma=rng.choice([.06,.16,.30],size=n)
    sigma=position_sigma[:,None,None]
    noise=rng.normal(size=(n,4,2))*sigma
    pos=unit(u+np.einsum('nijk,nij->nik',sky,noise)/AS)
    measured=vel+rng.normal(size=vel.shape)*sigma*np.sqrt(2)
    x,y=lonlat(pos.reshape(-1,3))
    tab=pd.DataFrame(dict(ra=x,dec=y,mjd=t.ravel(),code=code.ravel(),hours=1.,mag=22.,
            rmin=110.,rmax=2050.,err=np.repeat(position_sigma,4)*np.sqrt(2),
            vx=measured[:,:,0].ravel(),vy=measured[:,:,1].ravel()))
    return tab,r,position_sigma,u[:,3]

def main(number,seed):
    d,r,s,truth=generate(number,seed)
    q=LongRange(d)
    q.fn=compile_filter()
    q.buf=np.empty(1000,dtype='i8')
    q.trials=0
    # Each orbit appears only once. Test only its own first three visits,
    # with the same gates. This is not a test of false association rates.
    diag=[]
    start=time.monotonic()
    for n in range(len(r)):
        j=4*n+1
        candidate=[j-1,j+1]
        ok=np.isin(candidate,q.pairs(j)).all()
        outcome=dict(radius=r[n],sigma=s[n],pair=ok,seed=False,recovered=False,error=np.nan)
        if ok:
            h=list(screen(q,j,np.array([j-1]),np.array([j+1])))
            if h:
                z=h[0]
                st=np.array(z[7:])
                k=j+2
                o=q.o[k]
                dt=q.t[k]-z[3]
                tau=dt-norm(st[:3])/C
                for _ in range(3):
                    pos=drift(st,tau)-o
                    tau=dt-norm(pos)/C
                err=norm(unit(pos)-truth[n])*AS
                outcome.update(seed=True,error=err,recovered=err<5.)
        diag.append(outcome)
        if (n+1)%1000==0:print(n+1,round(time.monotonic()-start,2),flush=True)
    df=pd.DataFrame(diag)
    df.to_csv(DATA/'far_control.csv',index=False)
    print('total',len(df),df[['pair','seed','recovered']].sum().to_dict(),flush=True)
    for col in ['radius','sigma']:
        print(df.groupby(col).agg(trials=('pair','size'),pairs=('pair','sum'),seeds=('seed','sum'),
              predicted=('recovered','sum'),median_arcsec=('error','median')).round(4),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--number',type=int,default=1000)
    p.add_argument('--seed',type=int,default=204)
    opt=p.parse_args()
    main(opt.number,opt.seed)
