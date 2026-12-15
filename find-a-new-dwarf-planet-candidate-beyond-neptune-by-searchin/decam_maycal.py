"""Measure local reference fluxes with the same compact filter used on the May difference."""
from decam_maydiff import *
from skymapper import get,cone
from scipy.spatial import cKDTree
from sky import AS,vec,norm
def query():
    return ('SELECT id,ra,dec,ndet,deltamjd,rmag,rerr,rrms,fwhm,flags,class_star,asemi,bsemi FROM ext.nsc_dr2 WHERE '+
        cone(269.55915,-27.0479,.021,'ra','dec')+
        ' AND ndet>=3 AND rmag BETWEEN 15.5 AND 23.6 AND rerr BETWEEN 0.001 AND 0.15 AND flags<=3')
def download(folder=directory):
    d=get(query())
    print('local catalog',len(d),'longer than 90 d',sum(d.deltamjd>90),flush=True)
    d.to_csv(folder/'standards.csv',index=False)
def standards(s,r,d):
    # Use unsaturated, stable, isolated comparison objects with a stellar profile.
    du=cKDTree(vec(d.ra,d.dec)).query(vec(d.ra,d.dec),k=2)[0][:,1]*AS
    ok=(d.deltamjd>250)&(d.ndet>=10)&(d.rrms<.14)&(d.rerr<.04)&(d.class_star>.6)&(du>2.1)&d.rmag.between(16.8,21.0)
    b=d[ok].copy()
    p=pixels(s,b[['ra','dec']].to_numpy())
    image=fftconvolve(np.where(np.isfinite(s.im),s.im,0.),r.weight,mode='same')
    raw=sample(SimpleNamespace(valid=r.valid,score=image),p)
    d0=sample(r,p)
    b['flux']=raw
    b['diff']=d0*r.noise
    b=b[b.flux>0].copy()
    b['zp']=b.rmag+2.5*np.log10(b.flux)
    z=b.zp.median()
    print('standards',len(b),'zp',np.round(b.zp.quantile([.1,.5,.9]).to_numpy(),3),'mad',round(mad(b.zp.to_numpy()),4),flush=True)
    return z,b
def injected(s,r,pos,flux):
    # A compact linear filter permits exact sampling of the response to
    # added Gaussian sources. Include the subpixel phase at every injection.
    ix=np.floor(pos).astype(int)
    radii=np.arange(-(r.weight.shape[0]//2)-1,r.weight.shape[0]//2+3)
    x,y=np.meshgrid(radii,radii)
    power=np.zeros(len(pos))
    for i in range(0,len(pos),400):
        a=pos[i:i+400]-ix[i:i+400]
        h=np.exp(-.5*((x[None,:,:]-a[:,0,None,None])**2+(y[None,:,:]-a[:,1,None,None])**2)/r.width**2)
        h/=h.sum(axis=(1,2))[:,None,None]
        inc=np.zeros(len(a))
        n=r.weight.shape[0]
        for j in range(2):
            for k in range(2):
                part=np.sum(h[:,1+j:1+j+n,1+k:1+k+n]*r.weight[None,:,:],axis=(1,2))
                inc+=part*np.abs(1.-j-a[:,1])*np.abs(1.-k-a[:,0])
        power[i:i+len(inc)]=inc*flux/r.noise
    return power
def summary(num=204186,ref=0,folder=directory):
    stars=pd.read_csv(folder/'standards.csv')
    t=pd.read_csv(folder/'plan.csv').set_index('expnum').loc[num]
    q=forecast().set_index('expnum').loc[num]
    coords=np.array([[q[k+'ra'],q[k+'dec']] for k in labels])
    out=[];bodies=[]
    for s in chips(num,folder):
        loc=pixels(s,coords)
        r=response(s,warp(s,list(chips(ref,folder))),t.fwhm/.263/2.355,loc)
        if r is None:continue
        zp,b=standards(s,r,stars)
        bodies.append(b.assign(chip=s.name))
        for label,rd,pos in zip(labels,coords,loc):
            pts=pixels(s,unproject(shifts(),rd))
            scores=sample(r,pts)
            if not np.isfinite(scores[0]):continue
            wide=sample(SimpleNamespace(score=r.broad,valid=r.valid),pts)
            u=stats(scores)
            v=stats(wide)
            flux=10**(.4*(zp-22.5))
            delta=injected(s,r,pts,flux)
            threshold=np.nanquantile(scores[1:],.99)
            ok=np.isfinite(scores[1:])
            k=sum(((scores[1:]+delta[1:])>threshold)&ok)
            out.append(dict(num=num,ref=ref,chip=s.name,label=label,scale=r.ratio,ksum=r.ksum,noise=r.noise,zp=zp,n=len(b),
                        **u,broad=v['score'],broad_above=v['above'],r22p5=flux,expected=delta[0],recovered=k,threshold=threshold))
    h=pd.DataFrame(out)
    print(h.round(3).to_string(index=False),flush=True)
    return h,pd.concat(bodies,ignore_index=True)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--download',action='store_true')
    a.add_argument('--num',type=int,default=204186)
    a.add_argument('--ref',type=int,default=0)
    p=a.parse_args()
    if p.download:download()
    summary(p.num,p.ref)
