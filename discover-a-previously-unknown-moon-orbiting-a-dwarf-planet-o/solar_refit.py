"""Fit Lambert starting points with differential solar acceleration included."""
from lambert import *
def refine(cut,lower=0):
    for sign in [-1,1]:
        a=np.load(f'hyp{sign}.npz')['models']
        sample=a[(a[:,0]<cut)&(a[:,0]>=lower)]
        for j,row in enumerate(sample):
            gm=row[1]
            x0=np.r_[row[2]/1e6,row[4:7]]
            p1,p2=row[12:14],row[14:16]
            def residual(x):
                return np.r_[simulate(x,gm,DT,rot,D2,offset=p1)-p2,simulate(x,gm,tj,jmat,dj,offset=p1)-row[8:10]]
            try:
                res=least_squares(residual,x0,diff_step=1e-5,max_nfev=18)
                x=res.x
                aug=simulate(x,gm,augt,augm,augd,offset=p1)
                energy=.5*np.sum(x[1:]**2)-gm*1e6/np.hypot(x[0]*1e6,norm(p1)*(D1+x[0]*1e6)/MAS)
                print(sign,j,*np.round([row[0],gm,*x,norm(res.fun),energy,*aug,*p1,*p2,*row[8:10]],7),flush=True)
            except (ValueError,AssertionError,FloatingPointError):
                print(sign,j,*([np.nan]*16),flush=True)
def summary(path):
    a=np.loadtxt(path)
    for sign in [-1,1]:
        m=a[a[:,0]==sign]
        ok=m[(m[:,8]<.1)&(m[:,9]>0)]
        print(sign,len(m),'converged',sum(m[:,8]<.1),'positive',len(ok))
        if not len(ok):continue
        r=norm(ok[:,10:12])
        print('August mas',np.percentile(r,[0,5,50,95,100]))
        print('smallest',ok[r.argmin()])
if __name__=='__main__':
    if sys.argv[1]=='report':summary(sys.argv[2])
    else:refine(*map(float,sys.argv[1:]))
