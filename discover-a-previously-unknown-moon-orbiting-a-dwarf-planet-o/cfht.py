"""Check CFHT astrometry, compare NT33 with local Gaia stars and calculate trails."""
from megacam import *
from gaia import gaia
from ground import peak
from scipy import ndimage as ndi
def frames():
    rs=[r for r,_ in table()]
    mid=ephem(rs,True)
    for i,(r,e) in enumerate(zip(rs,mid)):
        name=r['Image'];date=0 if i<3 else 3
        path=cache/(name+'-cut.fits')
        if not path.exists():continue
        g=cache/f'gaiacfht{date}.csv'
        if not g.exists():gaia(f'cfht{date}',*mid[date,1:3])
        a,h=fits.getdata(path,header=True)
        w=WCS(h)
        a=a.astype(float)-np.median(a)
        sigma=np.median(abs(a))*1.4826
        cat=np.genfromtxt(g,delimiter=',',skip_header=1)
        dec=np.cos(np.deg2rad(e[2]))
        sky=cat[:,1:3]+np.nan_to_num(cat[:,3:5])*6.7/3600000/[dec,1]
        points=w.all_world2pix(sky,0)
        center=w.all_world2pix([e[1:3]],0)[0]
        refs=[]
        for k,(x,y) in enumerate(points):
            if min(x,y,a.shape[1]-x,a.shape[0]-y)<15:continue
            f=peak(a,x,y,k=10)
            if f[2]>15*sigma and f[2]<30000 and np.linalg.norm(f[:2]-[x,y])<4.5:refs.append((k,f))
        if len(refs)<4:print('skip',name,len(refs));continue
        idx=np.array([k for k,f in refs])
        vals=np.array([f for k,f in refs])
        dp=vals[:,:2]-points[idx]
        off=np.median(dp,axis=0)
        target=peak(a,*(center+off),k=10)
        # Local east/north (arcsec) to detector matrix.
        matrix=(w.all_world2pix(e[1:3]+np.diag([1/dec,1])/3600,0)-center)
        rate=(mid[date+1,1:3]-mid[date,1:3])*[dec,1]*3600/(mid[date+1,0]-mid[date,0])/86400
        trail=rate@matrix*h['EXPTIME']
        print(name,'stars',len(refs),'median residual pix',round(np.median(np.linalg.norm(dp-off,axis=1)),2),
              'target residual',np.round(target[:2]-center-off,3),'trail',np.round(trail,2),'target',np.round(target[2:6],3),
              'stars',np.round(np.median(vals[:,3:6],axis=0),3),flush=True)
        yield name,a,sigma,target,idx,vals,matrix,trail
if __name__=='__main__':
    for name,a,sigma,f,idx,v,M,t in frames():
        print(np.round(M,2))
        if name.startswith('27837'):print(np.round(np.c_[idx,v[:,2:6]],2))
