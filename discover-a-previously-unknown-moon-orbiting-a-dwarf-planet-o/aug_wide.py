"""Local PSF photometry at predicted August coordinates, across three filters."""
from ice import *
import sys
Y,X=np.mgrid[-6:7,-6:7]
use=np.hypot(X,Y)<=6
def stamps(im,pos):
    return ndi.map_coordinates(im,[Y[use]+pos[:,1,None],X[use]+pos[:,0,None]],order=3,prefilter=False)
def measure(key,rs,m):
    a,p,tr=align(key,rs) if key[1]=='J' else extras(key,rs)
    refs=stars(a,p)[:4]
    # Sky offsets in arcsec to NIRI pixels, using the August Gaia solution.
    pos=m@np.array([[-8.58945,.00393],[.00501,8.58794]])/1000
    rng=np.random.default_rng(20090906)
    bg=rng.uniform(-230,230,(6000,2))
    Q=np.linalg.qr(np.stack([np.ones_like(Y),X,Y])[:,use].T)[0]
    wings=[];libs=[];signal=[];noise=[];sig=[]
    for im,c,t in zip(a,p,tr):
        u,v,h=peak(im,*(c+t+coords[key[0]]))[:3]
        lib=[];extended=[]
        for _,i,j in refs:
            x,y,k=peak(im,*(c+[i,j]))[:3]
            lib.append(stamps(im,np.array([[x,y]]))[0]*h/k)
            yy,xx=np.mgrid[-11:12,-11:12]
            r=np.hypot(xx,yy)
            outer=ndi.map_coordinates(im,[yy+y,xx+x],order=3,prefilter=False)*h/k
            extended.append((outer-np.median(outer[r>9]))*np.clip((11-r)/2,0,1))
        wings.append(extended)
        libs.append(lib)
        signal.append(stamps(im,pos+[u,v]))
        b=stamps(im,bg+c+t)
        noise.append(b)
        sig.append(np.median(abs(b))*1.4826)
    libs=np.array(libs)
    noise=np.array(noise)
    sig=np.array(sig)
    ok=(np.abs(noise)/sig[:,None,None]).max(axis=(0,2))<10
    noise=noise[:,ok][:,:4096]
    print(key,'sky samples',noise.shape[1],'refs',refs,flush=True)
    for drop in range(len(refs)):
        psf=np.median(np.delete(libs,drop,axis=1),axis=1)
        z=(psf-(psf@Q)@Q.T)/sig[:,None]**2
        z/=(z*psf).sum()
        gain=(z*libs[:,drop]).sum()
        obs=np.einsum('ijp,ip->j',signal,z)
        null=np.einsum('ijp,ip->j',noise,z)
        # Account for primary spillover into the fitted background plane.
        contamination=np.zeros(len(pos))
        for w,b in zip(wings,z):
            contaminant=ndi.map_coordinates(w[drop],[Y[use]+11+pos[:,1,None],X[use]+11+pos[:,0,None]],order=3)
            contamination+=contaminant@b
        obs-=contamination
        print(drop,'gain',round(gain,3),'observed 0/50/100',np.round(np.percentile(obs,[0,50,100]),4),'noise 1/50/99',np.round(np.percentile(null,[1,50,99]),4))
        for q in [.08,.10,.12]:
            # Compare against injected secondary light after primary correction.
            rank=np.searchsorted(np.sort(null+q*gain),obs)
            print('ratio',q,'largest count <= observed',rank.max(),'locations >= 5%',sum(rank>=.05*len(null)),'of',len(pos),'weakest exclusion',m[obs.argmax()],flush=True)
if __name__=='__main__':
    a=np.loadtxt(sys.argv[1])
    m=a[(a[:,8]<.1)&(a[:,9]>0),10:12]
    for key,rs in groups().items():
        if key[0]=='2009-08-06' and (key[1]=='J' or len(rs)==18):measure(key,rs,m)
