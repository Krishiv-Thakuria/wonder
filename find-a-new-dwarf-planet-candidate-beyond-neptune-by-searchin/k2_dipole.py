"""Differential test within the 300-second W84 sequence, including reversed motion."""
from k2_parallax import *
from scipy.ndimage import gaussian_filter,map_coordinates,minimum_filter,maximum_filter
from scipy.special import erf
from itertools import combinations
from scipy.spatial import cKDTree

def frames(numbers,folder=earthdir,margin=150):
    grid,xy,axis=skygrid(547329,547329,margin=margin)
    center=xy[0]
    out=[]
    for n in numbers:
        im,mask,src,sigmas=project(n,grid,folder)
        obj=forecast(n)
        meta=json.loads((folder/str(n)/'primary.json').read_text())
        c=vec(obj.ra,obj.dec)@axis.T
        loc=center+c[:2]/c[2]*AS/scale
        print(n,'local position',loc.round(3),'sigmas',sigmas,'sky fluctuation',robust(im[mask])[1].round(1),flush=True)
        out.append(SimpleNamespace(im=im,mask=mask,src=src,sigmas=sigmas,
                n=n,loc=loc,magzero=float(meta['MAGZERO']),exptime=float(meta['EXPTIME'])))
    return out,axis,center

def residual(a,b,valid,s1,s2,hole):
    width=max(s1,s2)+.20
    f=gaussian_filter(a,np.sqrt(width**2-s1**2))
    g=gaussian_filter(b,np.sqrt(width**2-s2**2))
    x,y=np.indices(f.shape)
    gy,gx=np.gradient(g)
    gxy,gxx=np.gradient(gx)
    gyy=np.gradient(gy,axis=0)
    mat=np.stack([g,gx,gy,gxx,gyy,gxy,x/x.max(),y/y.max(),np.ones_like(f)],axis=-1)
    use=valid&~hole
    keep=use
    for i in range(6):
        if keep.sum()<800:raise ValueError('too few sky samples')
        coef=np.linalg.lstsq(mat[keep],f[keep],rcond=None)[0]
        diff=f-mat@coef
        med,mad=robust(diff[use])
        keep=use&(abs(diff-med)<4.*mad)
    if not .45<coef[0]<2.2:raise ValueError('unexpected relative scale')
    # Limit the influence of bright-star artifacts. Propagate the valid
    # region through the filter. Do not smooth through a masked aperture.
    bounded=np.where(valid,np.clip(diff-med,-15*mad,15*mad),0.)
    z=gaussian_filter(bounded,1.55)
    good=minimum_filter(valid,9,mode='constant')>0
    sky=gaussian_filter(np.clip(bounded,-5*mad,5*mad),9.)/np.maximum(gaussian_filter(valid.astype(float),9.),.05)
    k=z-sky
    t,s=robust(k[good])
    return np.where(good,(k-t)/s,0.),good,coef,mad

def pair(a,b,offsets,plants=None):
    va,vb=a.im,b.im
    if plants is not None:
        va=va+plants[a.n];vb=vb+plants[b.n]
    label=(a.src*100+b.src)*(a.mask&b.mask)
    ok=(label>0)&(minimum_filter(label,17,mode='constant')==maximum_filter(label,17,mode='constant'))
    y,x=np.indices(label.shape)
    hole=(abs(x-a.loc[0])<59)&(abs(y-a.loc[1])<15)
    z=np.zeros_like(va)
    good=np.zeros_like(ok)
    for key in np.unique(label[ok]):
        mask=ok&(label==key)
        if (mask&~hole).sum()<1600:continue
        diff,use,coef,mad=residual(va,vb,mask,a.sigmas[key//100],b.sigmas[key%100],hole)
        if plants is None:print('pair',a.n,b.n,key,use.sum(),coef[:6].round(3),round(mad,2),flush=True)
        z[use]=diff[use]
        good|=use
    q=offsets[:,None,:]+np.stack([a.loc,b.loc])
    u=q.reshape(-1,2)
    score=at(z,*u.T).reshape(-1,2)
    valid=at(good.astype(float),*u.T).reshape(-1,2).min(axis=1)>.995
    val=score[:,0]-score[:,1]
    if valid.sum()<200:return val,np.zeros_like(valid),z,good
    t,s=robust(val[valid])
    return (val-t)/s,valid,z,good

def calculate(f,offsets,plants=None,save=False):
    scores=[];support=[];wt=[]
    for a,b in combinations(f,2):
        value,use,z,good=pair(a,b,offsets,plants)
        if save and plants is None:
            np.savez_compressed(earthdir/f'pair-{a.n}-{b.n}.npz',filtered=z,mask=good,xy=[a.loc,b.loc])
        scores.append(value)
        support.append(use)
        wt.append(norm(b.loc-a.loc))
    w=np.array(support)*np.array(wt)[:,None]
    response=np.sum(w*np.clip(scores,-10.,10.),axis=0)/np.maximum(np.sqrt((w*w).sum(axis=0)),.001)
    num=np.sum(support,axis=0)
    valid=num>=max(1,len(wt)//2)
    t,s=robust(response[valid])
    return np.where(valid,(response-t)/s,np.nan),num
def run(numbers,save=False):
    f,axis,center=frames(numbers)
    y,x=np.mgrid[-119:120,-119:120]
    off=np.c_[x.ravel(),y.ravel()]
    z,count=calculate(f,off,save=save)
    r=forecast(547329)
    cov=np.array([[r.xx,r.xy],[r.xy,r.yy]])/scale**2
    dist=np.sqrt(np.sum((off@np.linalg.inv(cov))*off,axis=1))
    result=pd.DataFrame(dict(dx=off[:,0],dy=off[:,1],z=z,n=count,sigma=dist))
    print('center',result.nsmallest(1,'sigma').to_string(index=False),flush=True)
    near=result[result.sigma<3.]
    print('usable grid',near.z.notna().sum(),len(near),flush=True)
    peaks=maximum_filter(np.nan_to_num(z.reshape(x.shape),nan=-1e6),size=7).ravel()==z
    print(result[peaks&(dist<3.)].nlargest(7,'z').round(3).to_string(index=False),flush=True)
    print('range +/-3 sigma',near.z.min(),near.z.max(),flush=True)
    if save:result.to_csv(earthdir/('motion-'+str(len(numbers))+'.csv.gz'),index=False)
    return f,result
if __name__=='__main__':run([int(k) for k in sys.argv[1:] if k.isdigit()],'--save' in sys.argv)
