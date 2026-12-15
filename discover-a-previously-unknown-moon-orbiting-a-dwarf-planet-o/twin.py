"""Nonlinear two-source fits in individual NIRI frames at native sampling."""
from groundfit import *
from scipy.optimize import least_squares
yy,xx=np.mgrid[-7:8,-7:8]
mask=np.hypot(yy,xx)<=6
Y,X=yy[mask],xx[mask]
def inputs(key,rs,drop=-1):
    a,p,track=align(key,rs)
    refs=stars(a,p)[:5]
    pts=[];pos=[];kernels=[];sig=[];amp=[]
    for im,c,dr in zip(a,p,track):
        obs=peak(im,*(c+dr+coords[key[0]]))
        ft=[]
        for m,(_,i,j) in enumerate(refs):
            if drop==m:continue
            u,v,h=peak(im,*(c+[i,j]))[:3]
            t=ndi.map_coordinates(im,[yy+v,xx+u],order=3)
            t-=np.median(t[~mask])
            ft.append(t/h)
        core=np.median(ft,axis=0)
        kernels.append(ndi.spline_filter(core))
        i,j=np.rint(obs[:2]).astype(int)
        pts.append(im[j+Y,i+X]);pos.append(obs[:2]-[i,j]);amp.append(obs[2])
        s=im[j-25:j+26,i-25:i+26]
        sig.append(1.4826*np.median(abs(s-np.median(s))))
    return np.array(pts),np.array(pos),np.array(kernels),np.array(sig),np.array(amp)
def solve(data,ix):
    pts,pos,ker,sig,amp=[a[ix] for a in data]
    def model(u,v):
        return np.array([ndi.map_coordinates(t,[Y+7-y,X+7-x],order=3,prefilter=False) for t,x,y in zip(ker,u,v)])
    def residual(p):
        u,v=p[:2*len(ix)].reshape(2,-1)
        m=model(u,v)
        if len(p)>2*len(ix):
            dx,dy,q=p[-3:]
            m+=q*model(u+dx,v+dy)
        m-=m.mean(axis=1)[:,None]
        s=pts-pts.mean(axis=1)[:,None]
        coef=(m*s).sum(axis=1)/(m*m).sum(axis=1)
        return ((s-coef[:,None]*m)/sig[:,None]).ravel()
    single=least_squares(residual,pos.T.ravel(),loss='soft_l1',f_scale=2,max_nfev=25)
    sols=[]
    for angle in np.arange(0,360,45)*np.pi/180:
        pars=np.r_[single.x,2.6*np.cos(angle),2.6*np.sin(angle),.10]
        bound=np.r_[np.full(len(single.x),2),4.5,4.5,.5]
        lower=-bound;lower[-1]=0
        fit=least_squares(residual,pars,bounds=(lower,bound),loss='soft_l1',f_scale=2,max_nfev=45)
        sols.append(fit)
    best=min(sols,key=lambda fit:fit.cost)
    print('split',ix[0],ix[-1],len(ix),'dCost',round(single.cost-best.cost,2),'dx dy q',np.round(best.x[-3:],4),flush=True)
if __name__=='__main__':
    for key,rs in groups().items():
        if key[1]!='J' or key[0][:4]!='2009':continue
        print(key,flush=True)
        d=inputs(key,rs)
        for ix in [np.arange(12),np.arange(6),np.arange(6,12),np.arange(0,12,2),np.arange(1,12,2)]:solve(d,ix)
