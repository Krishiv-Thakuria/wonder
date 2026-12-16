"""Evaluate the disputed nominal linkage in all three 2015 June 24 W84 images."""
from decam_komiddle import *
from decam_g5jpl import position
from orbit import Fit
from contextlib import redirect_stdout
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
pkg=root/'ko15'

def freeze():
    pkg.mkdir(exist_ok=True)
    for n in seq:shutil.copyfile(home/f'ko-{n}.fits',pkg/f'ko-{n}.fits')
    for name in ('ps1.csv','gaia.csv','forecasts.csv','points.csv','fits.csv','peaks.csv','held.csv'):
        shutil.copyfile(storage/name,pkg/name)

def catalog_path(t):
    cat=pd.read_csv(root/'jpl-check.csv',dtype={'pdes':str})
    state,epoch=position(cat[cat.pdes=='2015 KO162'])
    a=pd.read_csv(root/'published.csv')
    sig=np.where(a.site=='X05',.12,.28)
    h=Fit(a.mjd,a.site,a.ra,a.dec,sig,epoch=epoch[0],limits=(49000.,63000.)).solve(state[0])
    u,cv,dist=h.predict(t,'W84')
    h.state=state[0]
    v,_,_=h.predict(t,'W84')
    print('refit',u,'axis sigmas',np.sqrt(np.linalg.eigvalsh(cv)[1]),'distance',dist)
    print('JPL displacement arcsec',AS*norm(vec(*v.T)-vec(*u.T)))
    return u,cv,v
def difference(frames,ampl=None):
    raw=[]
    for i,f in enumerate(frames):
        im,w,h,v=f.raw
        if ampl is not None:im=im+ampl[i]
        raw.append((im,w,h,v))
    diffs=[]
    for i,j in [(0,1),(0,2),(1,2)]:
        with redirect_stdout(io.StringIO()):p,g,k=subtract_pair(raw[i],raw[j])
        diffs.append((i,j,p,g))
    return diffs
def evaluate_paths(frames,diff,paths):
    n=len(paths)
    sig=np.zeros((n,3))
    for i,j,p,g in diff:
        x,y=frames[i].pixel(paths[:,[i,j]].reshape(-1,2)).T
        s=at(p,x,y)
        s[at(g.astype(float),x,y)<.999]=np.nan
        a,b=s.reshape(-1,2).T
        sig[:,i]+=.5*a
        sig[:,j]-=.5*b
    return sig
def insert(frames,path,mag):
    # Normalize the planted PSF using the same filter response as the local
    # r-band standards. The actual exposures have a broad VR passband.
    planes=[]
    for j,f in enumerate(frames):
        pts=f.pixel(path[:,j])
        x,y=np.mgrid[-12:13,-12:13]
        kernel=np.exp(-.5*(x*x+y*y)/f.sigma**2)
        peak=(gaussian_filter(kernel,f.sigma)-gaussian_filter(kernel,3.3*f.sigma))[12,12]
        im=np.zeros_like(f.a)
        flux=10**(.4*(f.zp-mag))/peak
        for xx,yy in pts:
            i=int(round(xx));k=int(round(yy))
            assert 13<=i<im.shape[1]-13 and 13<=k<im.shape[0]-13
            im[y+k,x+i]+=flux*np.exp(-.5*((x+i-xx)**2+(y+k-yy)**2)/f.sigma**2)
        planes.append(im)
    return planes
def stats(val):
    s=np.clip(val,-6,8).sum(axis=1)/np.sqrt(3.)
    return s,np.min(val,axis=1)
def test(where=pkg):
    d,origin,xy=ensemble()
    frames=[frame(d.loc[n],where,where) for n in seq]
    t=d.loc[seq,'mid'].to_numpy()
    u,cv,v=catalog_path(t)
    diff=difference(frames)
    for key,sky in [('JPL',v),('refit',u)]:
        s=evaluate_paths(frames,diff,sky[None])
        print(key,'raw responses',np.round([values(f,sky[j:j+1])[0][0] for j,f in enumerate(frames)],3),
              'difference',s.round(3))
    # Scan translations up to 3 sigma in the tangent plane of the refitted orbit.
    # Include a conservative extra 0.3 arcsec common position error.
    cov=cv[1]+np.eye(2)*.3**2
    grid=np.mgrid[-110:111,-110:111].reshape(2,-1).T*.125
    mah=((grid@np.linalg.inv(cov))*grid).sum(axis=1)
    grid=grid[mah<=9.]
    paths=np.stack([unproject(grid,a) for a in u],axis=1)
    a=evaluate_paths(frames,diff,paths)
    s,m=stats(a)
    print('29-point ellipse',len(s),'usable',np.isfinite(s).sum(),'max',np.nanmax(s).round(3),
          'best minimum',np.nanmax(m).round(3),'at highest score',a[np.nanargmax(s)].round(3))
    # Also test a family fit to the May positions alone.
    paths0=unproject(xy.reshape(-1,2),origin).reshape(-1,3,2)
    b=evaluate_paths(frames,diff,paths0)
    sb,mb=stats(b)
    print('May only',len(sb),'max',np.nanmax(sb).round(3),'best minimum',np.nanmax(mb).round(3))
    # Test the extended area at the nominal angular velocity. Reject strong
    # one-image events by inspecting the weakest of the three responses.
    off=np.mgrid[-156:157,-156:157].reshape(2,-1).T*.25
    allpaths=unproject((off[:,None]+project(u,u[1])[None]).reshape(-1,2),origin).reshape(-1,3,2)
    full=evaluate_paths(frames,diff,allpaths)
    ss,mm=stats(full)
    valid=np.isfinite(mm)
    dist=cKDTree(xy[:,1]).query(off)[0]
    print('area valid',valid.sum(),'min>3',sum(mm>3.),'min>4',sum(mm>4.))
    selected=[]
    for k in np.argsort(-np.where(valid,mm,-np.inf)):
        if not selected or min(norm(off[selected]-off[k]))>2.4:selected.append(k)
        if len(selected)==6:break
    print('strongest minima, offsets, 3 responses, gap from May family')
    print(np.c_[off,full,dist][selected].round(3))
    # Separated injection points trace position uncertainty without interference.
    axis=np.linalg.eigh(cov)[1][:,1]
    basis2=np.stack([axis,axis[::-1]*[1,-1]])
    out=[]
    for j in range(4):
        q=np.c_[np.arange(-10.,11.,5.)+(j%2-.5)*1.3,np.full(5,(j//2-.5)*1.2)]@basis2
        p=np.stack([unproject(q,a) for a in u],axis=1)
        for mag in [22.6,23.6,24.4]:
            v=evaluate_paths(frames,difference(frames,insert(frames,p,mag)),p)
            out.append(pd.DataFrame(dict(dx=q[:,0],dy=q[:,1],mag=mag,first=v[:,0],middle=v[:,1],last=v[:,2],
                min=v.min(axis=1),stack=stats(v)[0])))
    tests=pd.concat(out,ignore_index=True)
    print(tests.groupby('mag')['min'].agg(['min','median','max',lambda x:sum(x>3.)]).round(3).to_string())
    return tests
def verify(y):
    g,z,v=screen(pkg,pkg)
    b=forecast(pkg)
    a=evaluate(pkg,pkg,pkg)
    for name,d in [('peaks',g),('points',z),('fits',v),('forecasts',b),('held',a),('injection',y)]:
        old=pd.read_csv(pkg/(name+'.csv'))
        assert list(d.columns)==list(old.columns)
        f=d.select_dtypes('number')
        assert np.allclose(old[f.columns],f,equal_nan=True,atol=1.e-5)
        print('verified',name,len(d),flush=True)
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    y=test()
    if '--freeze' in sys.argv:y.to_csv(pkg/'injection.csv',index=False)
    if '--verify' in sys.argv:verify(y)
