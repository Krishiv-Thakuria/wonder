"""Check sensitivity at all directions around both 2009 J positions."""
from ice import *
import sys
Y,X=np.mgrid[-6:7,-6:7]
use=np.hypot(X,Y)<=6
Y=Y[use];X=X[use]
def rings(key,rs,n):
    a,p,tr=align(key,rs)
    step=5
    r,th=np.meshgrid([.3,.35,.4,.45,.5,.55,.6,.7,.8,1.,1.2,1.5,2.,2.5,3.],np.arange(0,360,step)*np.pi/180,indexing='ij')
    xy=np.c_[-8.59*(r*np.sin(th)).ravel(),8.58*(r*np.cos(th)).ravel()]
    refs=stars(a,p)[:4]
    # Distinct blank positions relative to the moving object, same track.
    rng=np.random.default_rng(15644)
    bg=rng.uniform(-218,218,(n*2,2))
    Q=np.linalg.qr(np.stack([np.ones_like(X),X,Y]).T)[0]
    obs=[];noise=[];lib=[];scales=[]
    def stamps(im,pos):
        return ndi.map_coordinates(im,[Y+pos[:,1,None],X+pos[:,0,None]],order=3,prefilter=False)
    for im,c,d in zip(a,p,tr):
        u,v,h=peak(im,*(c+d+coords[key[0]]))[:3]
        obs.append(stamps(im,xy+[u,v]))
        b=stamps(im,bg+c+d)
        noise.append(b)
        scales.append(1.4826*np.median(abs(b)))
        refs0=[]
        for _,i,j in refs:
            x,y,k=peak(im,*(c+[i,j]))[:3]
            yy,xx=np.mgrid[-12:13,-12:13]
            q=ndi.map_coordinates(im,[yy+y,xx+x],order=3,prefilter=False)
            rad=np.hypot(yy,xx)
            refs0.append((q-np.median(q[rad>10]))*h/k*np.clip((12-rad)/2,0,1))
        lib.append(refs0)
    scales=np.array(scales)
    noise=np.array(noise)
    noise=noise[:,(abs(noise)/scales[:,None,None]).max(axis=(0,2))<10][:,:n]
    assert noise.shape[1]==n
    lib=np.array(lib)
    for drop in range(4):
        z=np.median(np.delete(lib,drop,axis=1),axis=1)[:,Y+12,X+12]
        z=(z-(z@Q)@Q.T)/scales[:,None]**2
        z/=(z*lib[:,drop,Y+12,X+12]).sum()
        null=np.einsum('ijp,ip->j',noise,z)
        obs0=np.einsum('ijp,ip->j',obs,z)
        for w,b in zip(lib[:,drop],z):
            obs0-=ndi.map_coordinates(w,[Y+12+xy[:,1,None],X+12+xy[:,0,None]],order=3)@b
        for level in [.06,.08,.1,.12]:
            count=np.searchsorted(np.sort(null+level),obs0)
            for rad,row,amp in zip(r[:,0],count.reshape(r.shape),obs0.reshape(r.shape)):
                print(key[0],drop,level,rad,round(amp.max(),4),row.max(),sum(row>=n*.05),n)
if __name__=='__main__':
    for key,rs in groups().items():
        if key[0].startswith('2009') and key[1]=='J':rings(key,rs,int(sys.argv[1]))
