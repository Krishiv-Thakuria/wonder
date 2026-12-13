"""Massless-particle barycentric propagation and differential orbit correction."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from sky import AS, C, AU, MU, SYSTEM, planet, observer, vec, unit, norm, dot, basis, tdb, elements, lonlat

# https://ssd.jpl.nasa.gov/astro_par.html, pair the Earth-Moon mass with EMB.
gm=np.array([132712440041.27942,22031.868551,324858.592,403503.235625,42828.375816,
             126712764.1,37940584.8418,5794556.4,6836527.10058,975.5])*86400**2/AU**3
class Gravity:
    def __init__(self,t1,t2,step=4):
        ts=np.arange(np.floor(t1)-12,np.ceil(t2)+12,step)
        self.ephem=CubicSpline(ts,np.stack([planet(ts,i) for i in [10,1,2,3,4,5,6,7,8,9]],axis=1))
    def deriv(self,t,y):
        d=self.ephem(t)-y[:3]
        rr=dot(d,d)
        k=gm/rr**1.5
        a=k@d
        if y.size==6: return np.r_[y[3:6],a]
        A=(d.T*(3*k/rr))@d-np.eye(3)*k.sum()
        j=y[6:].reshape(6,6)
        return np.concatenate([y[3:6],a,j[3:].ravel(),(A@j[:3]).ravel()])
    def integrate(self,state,epoch,t1,t2,jac=False):
        y=np.r_[state,np.eye(6).ravel()] if jac else state
        sols=[]
        for t in [min(t1,epoch-1),max(t2,epoch+1)]:
            sol=solve_ivp(self.deriv,(epoch,t),y,method='DOP853',rtol=5e-12,atol=1e-14,
                         max_step=60,dense_output=True)
            if not sol.success: raise ValueError(sol.message)
            sols.append(sol.sol)
        def at(t):
            t=np.atleast_1d(t)
            out=np.empty((len(t),len(y)))
            for use,sol in zip([t<epoch,t>=epoch],sols):
                if use.any(): out[use]=sol(t[use]).T
            return out
        return at

class Fit:
    def __init__(self,t,code,ra,dec,sigma,epoch=None,limits=None):
        self.t=tdb(np.asarray(t))
        self.obs=observer(np.asarray(t),code)
        self.v=vec(np.asarray(ra),np.asarray(dec))
        self.axes=basis(self.v)[:,:2]
        self.sigma=np.broadcast_to(sigma,len(t))
        self.epoch=epoch if epoch is not None else self.t.mean()
        a,b=limits or (self.t.min(),self.t.max())
        self.g=Gravity(min(self.epoch,a,self.t.min()),max(self.epoch,b,self.t.max()))

    def initial(self,r):
        i,j=self.t.argmin(),self.t.argmax()
        def point(k):
            d=dot(self.obs[k],self.v[k])
            return self.obs[k]+self.v[k]*(np.sqrt(r*r-dot(self.obs[k],self.obs[k])+d*d)-d)
        x,y=point(i),point(j)
        w=(y-x)/(self.t[j]-self.t[i])
        return np.r_[x+w*(self.epoch-self.t[i]+r/C),w]

    def evaluate(self,state,t,o):
        at=self.g.integrate(state,self.epoch,t.min()-4,t.max()+1,True)
        te=t
        for i in range(4):
            y=at(te)
            delta=y[:,:3]-o
            rho=norm(delta)
            te=t-rho/C
        u=unit(delta)
        j=y[:,6:].reshape(-1,6,6)[:,:3,:]
        rv=y[:,3:6]
        delay=-np.einsum('ni,nij->nj',u,j)/(C+dot(u,rv))[:,None]
        dp=j+rv[:,:,None]*delay[:,None,:]
        du=(dp-u[:,:,None]*np.einsum('ni,nij->nj',u,dp)[:,None,:])/rho[:,None,None]
        return u,du,rho

    def solve(self,state):
        def fun(x):
            u,du,rho=self.evaluate(x,self.t,self.obs)
            self.res=AS*np.einsum('nij,nj->ni',self.axes,u-self.v)
            self.jac=AS*np.einsum('nij,njk->nik',self.axes,du)
            return (self.res/self.sigma[:,None]).ravel()
        def jac(x):
            return (self.jac/self.sigma[:,None,None]).reshape(-1,6)
        sol=least_squares(fun,state,jac=jac,x_scale='jac',ftol=1.e-11,xtol=1.e-14,max_nfev=45)
        self.state=sol.x
        self.chi2=np.sum(fun(sol.x)**2)
        self.rms=np.sqrt(dot(self.res,self.res).mean())
        self.cov=np.linalg.inv(sol.jac.T@sol.jac)
        return self
    def predict(self,t,code):
        u,du,rho=self.evaluate(self.state,tdb(np.asarray(t)),observer(np.asarray(t),code))
        j=np.einsum('nij,njk->nik',basis(u)[:,:2],du)*AS
        return np.stack(lonlat(u),-1),j@self.cov@j.swapaxes(1,2),rho

    def report(self):
        print('epoch',self.epoch,'state',self.state,'chi2',round(self.chi2,3),'dof',2*len(self.t)-6,'rms',round(self.rms,4))
        print('elements', {k:round(float(v),6) for k,v in elements(self.state).items()})
        print(self.res.round(3))
