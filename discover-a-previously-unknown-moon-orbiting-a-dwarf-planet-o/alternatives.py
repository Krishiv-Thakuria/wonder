"""Sensitivity of one wide, near-parallel solution branch to measurement errors."""
from flyby import *
augd=37.302509*AU
augt=(2455049.964-2459920.098)*86400-(augd-D1)/299792.458
augm=axes(311.80523,14.84627)@basis.T
def run(power):
    for j,z in enumerate(qmc.Sobol(d=7,seed=4209).random_base2(power)):
        p1=np.array([-24.458,-240.506])+(z[:2]-.5)*40
        p2=np.array([73.718,201.613])+(z[2:4]-.5)*50
        pj=np.array([-53,-229])+(z[4:6]-.5)*120
        gm=.66743*10**z[-1]
        def residual(x):
            return np.r_[simulate(x,gm,DT,rot,D2,offset=p1)-p2,simulate(x,gm,tj,jmat,dj,offset=p1)-pj]
        x=least_squares(residual,[-1.38,-1.04,-.31,-.12],diff_step=1e-5,max_nfev=20)
        aug=simulate(x.x,gm,augt,augm,augd,offset=p1)
        en=.5*np.sum(x.x[1:]**2)-gm*1e6/np.hypot(x.x[0]*1e6,np.linalg.norm(p1)*D1/MAS)
        print(j,*np.round([gm,*x.x,np.linalg.norm(x.fun),en,*aug],7),flush=True)
def report(path):
    a=np.loadtxt(path)
    ok=a[:,6]<.1
    for q in [ok,ok&(a[:,7]>0)]:
        print('fits',q.sum(),'of',len(q),'predicted Aug east/north/separation mas')
        print(np.round(np.percentile(np.c_[a[q,8:],np.linalg.norm(a[q,8:],axis=1)],[0,5,50,95,100],axis=0),2))
if __name__=='__main__':
    if sys.argv[1]=='report':report(sys.argv[2])
    else:run(int(sys.argv[1]))
