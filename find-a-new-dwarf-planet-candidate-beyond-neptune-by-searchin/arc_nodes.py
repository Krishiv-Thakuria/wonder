"""Find locally linear barycentric sky paths on three separate nights.
All angles are tangent-plane arcseconds. The observer and the direction
of each measurement are kept at their individual epochs.
"""
import numpy as np
import pandas as pd
from sky import AS,basis,vec,norm,dot,unit,lonlat,observer,tdb,C,SYSTEM
from scipy.spatial import cKDTree
from itertools import combinations
import time

class Arc:
    def __init__(self,d,site,center):
        self.d=d.reset_index(drop=True)
        self.site=site
        self.B=basis(vec(*center))
        self.utc=d.mjd.to_numpy()
        t,inv=np.unique(self.utc,return_inverse=True)
        self.time=tdb(t)[inv]
        self.O=(observer(t,site)@self.B.T)[inv]
        v=vec(d.ra,d.dec)@self.B.T
        self.x=AS*v[:,:2]/v[:,2:3]
        self.q=self.O[:,:2]*AS-self.x*self.O[:,2:3]
        self.V=d.V.to_numpy()
        self.groups={day:np.flatnonzero(self.utc.astype(int)==day) for day in np.unique(self.utc.astype(int))}
        self.trees={day:cKDTree(self.x[ii]) for day,ii in self.groups.items()}
        self.count=np.zeros(6,dtype=np.int64)
        self.start=time.monotonic()

    def endpoints(self,left,right,lo,hi,rad):
        t,x,q=self.time,self.x,self.q
        a,c=self.groups[left],self.groups[right]
        dt=t[c].max()-t[a].min()
        sep=dt*AS*(.019+.005)/lo+3.
        tree=self.trees[right]
        for off in range(0,len(a),96):
            chunk=a[off:off+96]
            m=tree.query_ball_point(x[chunk],sep)
            if not any(m):continue
            i=np.repeat(chunk,list(map(len,m)))
            k=c[np.concatenate([v for v in m if len(v)])]
            self.count[0]+=len(i)
            use=(abs(self.V[i]-self.V[k])<1.12)
            i,k=i[use],k[use]
            dx=x[k]-x[i]
            dq=q[k]-q[i]
            dt=t[k]-t[i]
            L=norm(dq)
            g=np.clip(-dot(dx,dq)/(L*L),1/hi,1/lo)
            # Range interval from the line-of-sight component parallel to
            # the baseline. Bound the transverse change by escape speed.
            for _ in range(2):
                w=np.minimum(1/lo,(AS*np.sqrt(2*SYSTEM/lo)*dt/lo+2*rad)/L)
                h=np.minimum(1/lo,g+w)
                w=(AS*np.sqrt(2*SYSTEM*h)*dt*h+2*rad)/L
            low=np.maximum(1/hi,g-w)
            high=np.minimum(1/lo,g+w)
            ok=norm(dx+dq*g[:,None])<AS*np.sqrt(2*SYSTEM*high)*dt*high+2*rad
            self.count[1]+=sum(ok)
            for indices in np.split(np.flatnonzero(ok),np.arange(12000,sum(ok),12000)):
                if len(indices):yield i[indices],k[indices],low[indices],high[indices]

    def middle(self,mid,i,k,low,high,rad):
        x,q,t=self.x,self.q,self.time
        b=self.groups[mid]
        g=(high+low)*.5
        j0=b[len(b)//2]
        s=(t[j0]-t[i])/(t[k]-t[i])
        dx=x[k]-x[i]
        dq=q[k]-q[i]
        pred=x[i]+dx*s[:,None]
        p=q[j0]-q[i]-dq*s[:,None]
        target=pred-g[:,None]*p
        vr=norm(dx+dq*g[:,None])/(t[k]-t[i])
        # Motion within the night and the projection term from observer
        # depth are accounted for before evaluating exact residuals.
        width=rad+norm(p)*(high-low)*.5+vr*np.max(abs(t[b]-t[j0]))
        width+=np.max(norm(self.O[b]-self.O[j0]))*AS*high
        width+=np.minimum(2.,abs(self.O[j0,2])*high)*norm(target-x[j0])
        m=self.trees[mid].query_ball_point(target,width)
        if not any(m):return
        ix=np.repeat(np.arange(len(i)),list(map(len,m)))
        j=b[np.concatenate([v for v in m if len(v)])]
        self.count[2]+=len(j)
        for start in range(0,len(j),90000):
            jj=j[start:start+90000]
            h=ix[start:start+90000]
            ii,kk=i[h],k[h]
            s=(t[jj]-t[ii])/(t[kk]-t[ii])
            p=q[jj]-q[ii]-dq[h]*s[:,None]
            y=x[jj]-x[ii]-dx[h]*s[:,None]
            l2=dot(p,p)
            g0=-dot(p,y)/np.maximum(1.e-8,l2)
            gamma=np.clip(g0,low[h],high[h])
            good=(norm(y+p*gamma[:,None])<rad)&(abs(self.V[jj]-.5*(self.V[ii]+self.V[kk]))<1.05)
            good&=norm(dx[h]+dq[h]*gamma[:,None])<AS*np.sqrt(2*SYSTEM*gamma)*gamma*(t[kk]-t[ii])+rad*2
            self.count[3]+=sum(good)
            if good.any():
                yield ii[good],jj[good],kk[good],gamma[good],np.sqrt(l2[good])

    def triples(self,minspan,maxspan,lo=29.,hi=500.,rad=.8,stop=lambda:False):
        for left,right in combinations(sorted(self.groups),2):
            if not minspan<=right-left<=maxspan:continue
            mids=[v for v in self.groups if left<v<right]
            if not mids:continue
            for i,k,low,high in self.endpoints(left,right,lo,hi,rad):
                if stop():return
                for mid in mids:
                    yield from self.middle(mid,i,k,low,high,rad)
            print('pair',left,right,'counts',self.count[:4].tolist(),'time',round(time.monotonic()-self.start,2),flush=True)

def limited(f,start,sigma=.0009):
    """Short-arc fit using a zero-centered line-of-sight speed prior (au/d)."""
    from scipy.optimize import least_squares
    axis=unit(np.mean(f.v,axis=0))
    row=np.r_[np.zeros(3),axis/sigma]
    def cost(st):
        u,du,d=f.evaluate(st,f.t,f.obs)
        f.res=AS*np.einsum('nij,nj->ni',f.axes,u-f.v)
        f.jac=AS*np.einsum('nij,njk->nik',f.axes,du)
        return np.r_[(f.res/f.sigma[:,None]).ravel(),row@st]
    def jac(st):
        return np.vstack([(f.jac/f.sigma[:,None,None]).reshape(-1,6),row])
    fit=least_squares(cost,start,jac=jac,x_scale='jac',ftol=1.e-11,xtol=1.e-14,max_nfev=35)
    f.state=fit.x
    f.chi2=np.sum(cost(fit.x)**2)
    f.rms=np.mean(dot(f.res,f.res))**.5
    f.cov=np.linalg.inv(fit.jac.T@fit.jac)
    return f
