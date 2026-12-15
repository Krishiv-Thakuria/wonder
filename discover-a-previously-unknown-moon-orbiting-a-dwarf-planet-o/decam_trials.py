"""Photometry at the sky offsets predicted by the mass-grid limiting cases."""
from decam_check import *
from fast_tides import fast
from flyby import *
Y,X=np.mgrid[-15:16,-15:16]
use=np.hypot(Y,X)<12
def project(path,e):
    g=np.loadtxt(path,usecols=[1,2,*range(11,18)])
    jd,ra,dec,au=e[:4]
    dt=(jd-2459920.098)*86400-(au*AU-D1)/299792.458
    mat=axes(ra,dec)@basis.T
    return g[:,:2],np.array([fast(q[3:7],q[2]*.66743,dt,mat,au*AU,offset=q[7:]*100) for q in g])/1000
def fit(k,e,path):
    info=inspect(k,e)
    if info is None:return
    a,f,peaks,sig,M=info
    keys,pos=project(path,e)
    trail=e[4:]@M*float(rows()[k]['Exptime'])/3600
    rng=np.random.default_rng(160+k)
    loc=np.column_stack([rng.integers(20,n-20,4200) for n in a.shape[::-1]])
    sky=a[loc[:,1,None]+Y[use],loc[:,0,None]+X[use]]
    sky=sky[np.max(abs(sky),axis=1)<7*sig][:2048]/f[2]
    print('trail pixels',trail,'noise samples',len(sky))
    def get(z):
        i,j=np.rint(z[:2]).astype(int)
        stamp=a[Y+j,X+i]
        return (stamp-np.median(stamp[~use]))/z[2],z[:2]-[i,j]
    z,c=get(f)
    lib=[]
    for star in sorted(peaks,key=lambda p:-p[2]):
        b,s=get(star)
        if np.max(abs(b[~use]))>.22:continue
        lib.append(np.mean([ndi.shift(b,(t*trail-s)[::-1],order=3) for t in np.linspace(-.45,.45,10)],axis=0))
    print('isolated references',len(lib))
    if len(lib)<3:return
    dv=pos@M+c
    def sample(m,x,y):
        return ndi.map_coordinates(m,[Y[use]+15-y,X[use]+15-x],order=3)
    def stars(m):return sample(m,dv[:,0,None],dv[:,1,None])
    for i in range(min(4,len(lib))):
        p=np.median(np.delete(lib,i,axis=0),axis=0)
        profile=sample(p,*c)
        dx=(sample(p,*(c+[.02,0]))-sample(p,*(c-[.02,0])))/.04
        dy=(sample(p,*(c+[0,.02]))-sample(p,*(c-[0,.02])))/.04
        Q=np.linalg.qr(np.stack([profile,dx,dy,np.ones_like(dx),X[use],Y[use]]).T)[0]
        b=stars(p)
        proj=b-(b@Q)@Q.T
        proj/=np.sum(proj*b,axis=1)[:,None]
        obs=proj@z[use]
        noise=sky@proj.T
        base=proj@sample(lib[i],*c)
        gain=np.sum(proj*stars(lib[i]),axis=1)
        for ratio in [.06,.09]:
            sim=noise+(base+ratio*gain)/(1+ratio)
            for key,xy,val,tau,count in zip(keys,pos,obs,np.std(noise,axis=0),np.sum(sim<=obs,axis=0)):
                print('test',k,i,ratio,*key,*np.round([*xy,val,tau],4),count,len(noise))
if __name__=='__main__':
    for k,e in enumerate(positions()[:int(sys.argv[1])]):fit(k,e,sys.argv[2])
