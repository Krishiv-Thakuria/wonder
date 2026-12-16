"""Test Kepler + X05 joint predictions on independent ground-based difference images."""
from k2_ground import *
from k2_na6 import alias
from decam_june1557 import at,robust,subtract
from scipy.ndimage import minimum_filter,maximum_filter
from types import SimpleNamespace
from contextlib import redirect_stdout
scale=.263
def forecast(n):
    a=pd.read_csv(alias/'decam.csv').set_index('expnum')
    return a.loc[n]
def chips(n,folder=earthdir):
    meta=json.loads((folder/str(n)/'primary.json').read_text())
    mid=meta['MJD-OBS']+meta['EXPTIME']/172800.
    paths=list((folder/str(n)).glob('crop-*.fits'))
    if n==547328 and not paths:
        # This optional exposure is excluded from the primary three-image test.
        paths=[folder/str(n)/'independent-35.fits']
        print('547328 supplementary CCD 35 only, complete archive failed MD5',flush=True)
    assert paths
    for path in sorted(paths):
        with fits.open(path,memmap=False) as f:
            assert f[0].verify_checksum()==1
            h=f[0].header
            a=f[0].data.astype('f4')
            assert h['EXPNUM']==n and abs(h['MJD']-mid)<1.e-4 and h['ARCHIVE']==meta['archive']
            yield SimpleNamespace(w=wcs(h),h=h,a=a,chip=h['CCDNUM'])
def coverage(n,folder=earthdir,target=None):
    b=forecast(n if target is None else target)
    print(n,b.ra,b.dec,flush=True)
    out=[]
    for k in chips(n,folder):
        x,y=k.w.all_world2pix([[b.ra,b.dec]],0,quiet=True)[0]
        h,w=k.a.shape
        dist=min(x,w-x-1,y,h-y-1)
        out.append(dict(n=n,chip=k.chip,x=x,y=y,width=w,height=h,edge=dist,fwhm=k.h['FWHM']))
    d=pd.DataFrame(out).sort_values('edge',ascending=False)
    print(d.head(3).round(2).to_string(index=False))
    return d
def skygrid(n,m,margin=116):
    a=forecast(n);b=forecast(m)
    u,v=vec(a.ra,a.dec),vec(b.ra,b.dec)
    axis=basis(unit(u+v))
    xy=AS/scale*(np.stack([u,v])@axis[:2].T)
    hx,hy=np.ceil(np.abs(xy).max(axis=0)).astype(int)+margin
    j,i=np.mgrid[-hy:hy+1,-hx:hx+1]
    points=unit(axis[2]+scale/AS*(i[...,None]*axis[0]+j[...,None]*axis[1]))
    radec=np.stack(lonlat(points),axis=-1)
    return radec,xy+[hx,hy],axis

def project(n,grid,folder=earthdir):
    shape=grid.shape[:2]
    img=np.zeros(shape)
    valid=np.zeros(shape,bool)
    src=np.zeros(shape,int)
    sigmas={}
    for k in chips(n,folder):
        a,h,w=k.a,k.h,k.w
        x,y=w.all_world2pix(grid.reshape(-1,2),0,quiet=True).T.reshape((2,)+shape)
        ny,nx=a.shape
        ok=(x>6)&(x<nx-7)&(y>6)&(y<ny-7)
        if not ok.any():continue
        use=(a!=0)&np.isfinite(a)&(a<h.get('SATURATE',35000.)*.90)
        ok&=at(use.astype('f4'),x,y)>.999
        if not ok.any():continue
        background=h['SKYBRITE'] if 'SKYBRITE' in h else float(np.median(a[use]))
        z=np.where(use,a-background,0.)
        img[ok]=at(z,x[ok],y[ok],3)
        valid[ok]=True
        src[ok]=k.chip
        sigmas[k.chip]=float(k.h['FWHM'])/2.355
    return img,valid,src,sigmas

def analyze(n,m,folder=earthdir,save=False,show=True,static=False):
    grid,xy,axis=skygrid(n,n if static else m,margin=164 if static else 116)
    pair=[]
    for k in [n,m]:
        pair.append(project(k,grid,folder))
    (a,va,ca,sa),(b,vb,cb,sb)=pair
    if static:
        mag=[json.loads((folder/str(k)/'primary.json').read_text())['MAGZERO'] for k in (n,m)]
        b*=10**(.4*(mag[0]-mag[1]))
    both=va&vb
    label=(ca*100+cb)*both
    good=(label>0)&(minimum_filter(label,29,mode='constant')==maximum_filter(label,29,mode='constant'))
    result=np.zeros_like(a)
    ok=np.zeros_like(both)
    if show:print(n,m,'predicted',xy.round(2),'pixels',int(good.sum()),'of',good.size)
    params=[]
    for idx in np.unique(label[good]):
        mask=good&(label==idx)
        if mask.sum()<1600:continue
        # Exclude the two prediction regions from the kernel solution.
        y,x=np.indices(mask.shape)
        use=mask.copy()
        for i,j in xy:use&=(x-i)**2+(y-j)**2>13.**2
        if use.sum()<1250:continue
        try:
            with redirect_stdout(io.StringIO()):
                diff,_,_,coef=subtract(a,b,use,sa[idx//100],sb[idx%100])
        except (AssertionError,ValueError,np.linalg.LinAlgError):continue
        if not np.isfinite(diff[mask]).all():continue
        result[mask]=diff[mask]
        ok[mask]=True
        if show:print(idx,'relative',coef[:6].round(3),'support',use.sum())
        params.append([idx,*coef])
    if not np.any(ok):
        print('no common footprint with a usable kernel',n,m,flush=True)
        return
    if save:
        np.savez_compressed(earthdir/f'difference-{n}-{m}.npz',z=result,ok=ok,axis=axis,xy=xy,params=np.array(params))
    return result,ok,xy,axis
if __name__=='__main__':
    numbers=[int(k) for k in sys.argv[1:] if k.isdigit()]
    static='--static' in sys.argv
    for n in numbers:coverage(n,target=numbers[0] if static else None)
    if len(numbers)==2:analyze(*numbers,save=True,static=static)
