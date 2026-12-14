"""Search independent nights for cross-season orbits without shared names.

Choose the middle sightline as the local z axis. At the central emission
epoch the transverse position is the projected observatory position. For
each other sightline h=(east,north)/z, central z and zdot imply
  v_xy = (O_xy - h O_z + h(f z + g zdot) - f O0_xy) / g .
Set the two transverse velocities equal, solve for z and zdot, update
light time and Lagrange coefficients and test the measured angular rates.
This fast filter is deliberately incomplete for singular geometries.
"""
import argparse,time
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sky import norm,unit,dot,basis,vec,SYSTEM,AS,C,DATA,tdb,observer,stations
from tracks import load

def fg(t,r,v):
    rr=norm(r)
    a=1./(2./rr-dot(v,v)/SYSTEM)
    n=np.sqrt(SYSTEM/a**3)
    es=dot(r,v)/np.sqrt(SYSTEM*a)
    ec=1-rr/a
    M=t*n
    E=M*a/rr
    for _ in range(5):
        se,ce=np.sin(E),np.cos(E)
        E-=(E-es*(ce-1)-ec*se-M)/(1+es*se-ec*ce)
    se,ce=np.sin(E),np.cos(E)
    r2=a*(1-ec*ce+es*se)
    return 1-a*(1-ce)/rr,t-(E-se)/n,-a*a*n*se/(rr*r2),1-a*(1-ce)/r2

def rates(r,v,o,od,b):
    d=r-o
    lite=(1+dot(unit(d),od)/C)/(1+dot(unit(d),v)/C)
    return np.einsum('nij,nj->ni',b,v*lite[:,None]-od)*(AS/24/norm(d))[:,None]

class Link:
    def __init__(self,df,shuffle=0,maglim=6.5,gate=3.5):
        self.df=df
        self.limit=maglim
        self.gate=gate
        self.m=df.mag.to_numpy()
        self.t=tdb(df.mjd.to_numpy())
        self.u=vec(df.ra.to_numpy(),df.dec.to_numpy())
        self.lo=df.rmin.to_numpy()
        self.hi=df.rmax.to_numpy()
        self.err=df.err.to_numpy()
        self.vel=df[['vx','vy']].to_numpy()
        self.o=observer(df.mjd.to_numpy(),df.code.values,True)
        h=df.hours.values/48
        self.od=(observer(df.mjd.to_numpy()+h,df.code.values,True)-observer(df.mjd.to_numpy()-h,df.code.values,True))/(2*h[:,None])
        if shuffle:
            rng=np.random.default_rng(shuffle)
            ang=rng.uniform(0,2*np.pi,len(df))
            self.u=unit(self.u+np.einsum('ni,nij->nj',np.stack([np.cos(ang),np.sin(ang)],1),basis(self.u)[:,:2])*120/AS)
        self.b=basis(self.u)
        self.tree=cKDTree(self.u)
        self.counts=np.zeros(6,dtype=np.int64)

    def pairs(self,j,min_days=140):
        k=np.asarray(self.tree.query_ball_point(self.u[j],.95))
        dt=abs(self.t[k]-self.t[j])
        # Broad, deliberately conservative angular and distance envelopes.
        floor=np.maximum(self.lo[k],self.lo[j])
        ceiling=np.minimum(self.hi[k],self.hi[j])
        keep=(dt>min_days)&(dt<9300)&(abs(self.m[k]-self.m[j])<=1.65)&(floor<ceiling+.005*dt+2)
        k,dt=k[keep],dt[keep]
        if not len(k): return k
        ro=np.maximum(25.,np.maximum(self.lo[j],self.lo[k])-.005*dt-1.5)
        move=norm(self.u[k]-self.u[j])
        keep=move<(1.12*np.sqrt(2*SYSTEM/ro)*dt+norm(self.o[k]-self.o[j])+.003)/ro
        k=k[keep]
        if not len(k):return k
        # Minimum transverse speed over a plausible common range interval.
        U=self.u[k]-self.u[j]
        O=self.o[k]-self.o[j]
        O-=dot(O,self.u[j])[:,None]*self.u[j]
        dt=abs(self.t[k]-self.t[j])
        lower=np.maximum(25.,np.maximum(self.lo[j],self.lo[k])-.005*dt-1.5)
        upper=np.minimum(self.hi[j],self.hi[k])+.005*dt+2
        d=np.clip(-dot(U,O)/np.maximum(dot(U,U),1e-20),lower,upper)
        keep=norm(d[:,None]*U+O)<np.sqrt(2*SYSTEM/lower)*dt*1.3+.02
        return k[keep]

    def search(self,j,adjacent=False):
        k=self.pairs(j,.65 if adjacent else 140)
        past=k[self.t[k]<self.t[j]]
        future=k[self.t[k]>self.t[j]]
        if adjacent:
            day1=self.t[j]-self.t[past]
            day2=self.t[future]-self.t[j]
            yield from self.combine(j,past[day1<=140],future[day2>140])
            yield from self.combine(j,past[day1>140],future[day2<=140])
        else:
            yield from self.combine(j,past,future)

    def combine(self,j,past,future,paired=False):
        if not len(past) or not len(future):return
        if paired and len(past)!=len(future):raise ValueError('misaligned pairs')
        total=len(past) if paired else len(past)*len(future)
        self.counts[0]+=total
        B=self.b[j]
        lj=self.o[j]@B.T
        # Pairwise local coordinates are computed only once per middle night.
        idx=np.r_[past,future]
        ti=self.t[idx]-self.t[j]
        obs=self.o[idx]@B.T
        uu=self.u[idx]@B.T
        h=uu[:,:2]/uu[:,2:]
        A=obs[:,:2]-h*obs[:,2:]
        for begin in range(0,total,60000):
            zix=np.arange(begin,min(begin+60000,total))
            ii=zix if paired else zix//len(future)
            kk=len(past)+(zix if paired else zix%len(future))
            mag=self.m[idx[ii]]-self.m[idx[kk]]
            # At very large distances even faint detections are worth testing.
            use=abs(mag)<1.65
            ii,kk=ii[use],kk[use]
            if not len(ii): continue
            fi,fk=np.ones(len(ii)),np.ones(len(ii))
            gi,gk=ti[ii],ti[kk]
            D=h[ii]-h[kk]
            for step in range(5):
                # Two scalar equations for range and radial rate.
                L=h[ii]*(fi/gi)[:,None]-h[kk]*(fk/gk)[:,None]
                R=(A[kk]-fk[:,None]*lj[:2])/gk[:,None]-(A[ii]-fi[:,None]*lj[:2])/gi[:,None]
                det=L[:,0]*D[:,1]-L[:,1]*D[:,0]
                det=np.where(abs(det)<1.e-23,np.nan,det)
                z=(R[:,0]*D[:,1]-R[:,1]*D[:,0])/det
                vz=(L[:,0]*R[:,1]-L[:,1]*R[:,0])/det
                sel=(z>24)&(z<440)&(abs(vz)<(.012 if step==0 else .005))
                if not step:
                    self.counts[1]+=sel.sum()
                if not sel.any():break
                ii,kk,D,z,vz,fi,gi=ii[sel],kk[sel],D[sel],z[sel],vz[sel],fi[sel],gi[sel]
                xy=(A[ii]+h[ii]*(fi*z+gi*vz)[:,None]-fi[:,None]*lj[:2])/gi[:,None]
                r=lj[:2]@B[:2]+z[:,None]*B[2]
                v=xy@B[:2]+vz[:,None]*B[2]
                ok=dot(v,v)*norm(r)<1.999999*SYSTEM
                if not ok.any(): break
                ii,kk,D,r,v,z=ii[ok],kk[ok],D[ok],r[ok],v[ok],z[ok]
                if step==0:self.counts[2]+=len(z)
                # Geometric range and transverse velocity constraints from night j.
                delta=rates(r,v,self.o[j],self.od[j],np.broadcast_to(B[:2],(len(z),2,3)))-self.vel[j]
                err=norm(delta)/self.err[j]
                good=(err<self.gate+(.8 if step<3 else 0))
                if step>0:
                    good&=(np.median(np.stack([self.m[idx[ii]],np.full(len(z),self.m[j]),self.m[idx[kk]]]),axis=0)-10*np.log10(z)<self.limit)
                if not good.any():break
                ii,kk,D,r,v,z,err=ii[good],kk[good],D[good],r[good],v[good],z[good],err[good]
                if step==4:self.counts[3]+=len(z)
                hits=[]
                for side in (ii,kk):
                    p=idx[side]
                    dt=ti[side]
                    # Light time using first-order range-rate extrapolation.
                    dt=dt-(norm(r+dt[:,None]*v-self.o[p])-(z-lj[2]))/C
                    f,g,fd,gd=fg(dt,r,v)
                    hits.append((f,g))
                    if step==4:
                        ra=r*f[:,None]+v*g[:,None]
                        va=r*fd[:,None]+v*gd[:,None]
                        dv=rates(ra,va,self.o[p],self.od[p],self.b[p,:2])-self.vel[p]
                        sep=norm(unit(ra-self.o[p])-self.u[p])*AS
                        hits[-1]+=(norm(dv)/self.err[p],sep)
                fi,gi=hits[0][:2]
                fk,gk=hits[1][:2]
                if step==4:
                    e1,s1=hits[0][2:]
                    e2,s2=hits[1][2:]
                    ok=(e1<self.gate)&(e2<self.gate)
                    self.counts[4]+=ok.sum()
                    ok&=np.maximum(s1,s2)<12
                    self.counts[5]+=ok.sum()
                    for hidx in np.flatnonzero(ok):
                        i,k=idx[ii[hidx]],idx[kk[hidx]]
                        yield dict(i=i,j=j,k=k,epoch=self.t[j]-(z[hidx]-lj[2])/C,
                                loss=e1[hidx]**2+err[hidx]**2+e2[hidx]**2,
                                sep=max(s1[hidx],s2[hidx]),H=np.median(self.m[[i,j,k]])-10*np.log10(z[hidx]),
                                **dict(zip(['x','y','z','vx','vy','vz'],np.r_[r[hidx],v[hidx]])))

def select(df,signif=2.8):
    k=(df.signif>signif)&(df.rms<.4)&(df.hours>.12)&(df.mag>0)&(df.code!='333')&df.code.isin([x.decode() for x in stations()])
    return df[k].copy().reset_index(names='orig')

def scan(args):
    df,_=load()
    s=select(df,args.snr)
    print('selected',len(s),'grid',args,flush=True)
    q=Link(s,args.shuffle,args.maglim,args.gate)
    out=DATA/args.tag
    out.mkdir(exist_ok=True)
    s.to_csv(out/'selected.csv',index=False)
    start=time.monotonic()
    for k in range(args.begin,min(len(s),args.end),args.block):
        path=out/f'batch{k}.csv'
        if path.exists():continue
        hits=[x for j in range(k,min(len(s),args.end,k+args.block)) for x in q.search(j)]
        tmp=path.with_suffix('.tmp')
        pd.DataFrame(hits,columns=['i','j','k','epoch','loss','sep','H','x','y','z','vx','vy','vz']).to_csv(tmp,index=False)
        tmp.replace(path)
        print(k,len(hits),q.counts.tolist(),round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for key,default in dict(begin=0,end=100000,shuffle=0,snr=2.8,maglim=6.5,gate=3.5,block=100,tag='triples').items():
        p.add_argument('--'+key,type=type(default),default=default)
    scan(p.parse_args())
