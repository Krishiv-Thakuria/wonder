"""Compare a stationary point source and prescribed May motion in four difference images."""
from decam_mayblend import *
from contextlib import redirect_stdout
import io
def analyze(folder=directory,delta=None,ref=853840):
    data=[]
    q=forecast().sort_values('mid')
    origin=q[['peakra','peakdec']].mean().to_numpy()
    scale=np.array([3600*np.cos(np.deg2rad(origin[1])),3600])
    v=(q[['peakra','peakdec']].to_numpy()-origin)*scale
    fixed=[]
    for j,num in enumerate(q.expnum):
        s,r,target,still=region(num,ref,folder)
        y,x=np.indices(s.im.shape)
        d=np.hypot(x-target[0],y-target[1])
        noise=mad(r.im[(d>10)&(d<24)&r.valid])
        keep=(d<=10)&r.valid
        obs=r.im[keep]
        g=np.c_[x[keep],y[keep]]
        b=np.c_[np.ones(len(obs)),g-target]
        xy=pixels(s,origin[None]+np.array([[0.,0.],[1.,0.],[0.,1.]])/scale)
        A=xy[1:]-xy[0]
        if delta is not None:xy[0]+=delta[j]@A
        fixed.append((s.w.all_pix2world(still[None]+s.offset,0)[0]-origin)*scale)
        def res(center,g=g,b=b,r=r,o=xy[0],A=A,obs=obs,noise=noise):
            gap=norm(g-o-center@A)
            h=np.c_[b,np.exp(-.5*(gap/r.width)**2)/(2*np.pi*r.width**2)]
            c=np.linalg.lstsq(h,obs,rcond=None)[0]
            return (h@c-obs)/noise,c[-1]
        fit=least_squares(lambda z:res(z)[0],np.zeros(2))
        err=np.sqrt(np.linalg.inv(fit.jac.T@fit.jac).diagonal())
        print(num,'fit',fit.x.round(4),'err',err.round(4),'target',v[j].round(4),'flux',round(res(fit.x)[1],1))
        data.append(res)
    print('June location',np.mean(fixed,axis=0))
    print('expected displacement arcsec',v[-1]-v[0])
    def total(pos):
        return np.concatenate([d(p)[0] for d,p in zip(data,pos)])
    def fit(model,init):
        sol=least_squares(lambda x:total(model(x)),init)
        err=np.sqrt(np.linalg.inv(sol.jac.T@sol.jac).diagonal())
        print('model',len(init),'value',sol.x.round(5),'errors',err.round(5),'cost',round(sol.cost*2,4),flush=True)
        return sol
    fixedfit=fit(lambda z:np.tile(z,(len(v),1)),np.zeros(2))
    moving=fit(lambda z:z+v,np.zeros(2))
    scaled=fit(lambda z:z[:2]+z[2]*v,np.array([0.,0.,1.]))
    dt=(q.mid.to_numpy()-q.mid.mean())[:,None]*24.
    free=fit(lambda z:z[:2]+z[2:]*dt,np.array([0.,0.,-2.,.1]))
    print('mean sky position',origin+moving.x/scale)
    return fixedfit,moving,scaled,free
if __name__=='__main__':analyze()
