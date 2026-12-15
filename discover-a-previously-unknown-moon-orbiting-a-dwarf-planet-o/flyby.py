"""Search for counterexamples to a binding claim using projected positions."""
from orbits import *
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
# JPL Horizons 444030; center 500@10, VECTORS, REF_PLANE FRAME, ICRF
# KM-S at JD 2459919.869 TDB, approximately the first Webb emission time.
sunstate=np.array([4.884609534969282e9,-2.573555953226203e9,2.184790310570655e9,
                   2.179178996994302,4.127367191848084,1.633848119905784])
basis=axes(330.82005,20.98300)
primary=np.r_[basis@sunstate[:3],basis@sunstate[3:]]
dj=37.554084*AU
tj=(2455007.056-2459920.098)*86400-(dj-D1)/299792.458
jmat=axes(312.66438,14.83988)@basis.T
def simulate(x,gm,t,mtx,dist,trace=False,offset=(-24.458,-240.506)):
    # Scaled input consists of initial depth (million km) and velocity (m/s).
    r=np.r_[np.array(offset)*(D1+x[0]*1e6)/MAS,x[0]*1e6]
    init=np.r_[primary,r,x[1:]*.001]
    def solar(p):
        return -1.32712440018e11*p/np.linalg.norm(p)**3
    evaluations=0
    def rhs(t,y):
        nonlocal evaluations
        evaluations+=1
        if evaluations>5000 or np.linalg.norm(y[6:9])<250:raise ValueError("impact or excessive integration steps")
        p=y[:3];d=y[6:9]
        a=solar(p)
        return np.r_[y[3:6],a,y[9:12],solar(p+d)-a-gm*d/np.linalg.norm(d)**3]
    sol=solve_ivp(rhs,(0,t),init,method='DOP853',rtol=1.e-10,atol=1.e-13,dense_output=trace)
    assert sol.success
    f=mtx@sol.y[6:9,-1]
    if trace:
        path=sol.sol(np.linspace(0,t,2001))
        rr=np.linalg.norm(path[6:9],axis=0)
        energy=.5*np.sum(path[9:12]**2,axis=0)-gm/rr
        print('depth km',round(f[2]),'min distance km',round(rr.min()),'min specific energy (m/s)^2',round(energy.min()*1e6,4))
    return f[:2]/(dist+f[2])*MAS
def check(m):
    gm=.667430*m
    # Conservative two-body Lambert upper bound on unbound travel time.
    print('M/1e19',m,'one endpoint at least km',round((DT*3*np.sqrt(gm/2))**(2/3)/2))
    def residual(x,show=False):
        v=simulate(x,gm,DT,rot,D2,show)
        j=simulate(x,gm,tj,jmat,dj,show)
        return np.r_[v-[73.718,201.613],j-[-53,-229]]
    x=least_squares(residual,[-1.4,-1.06,-.32,.026],diff_step=1e-5,max_nfev=80)
    print('initial state',x.x, 'residual mas',residual(x.x,True),flush=True)
if __name__=='__main__':
    for m in [1,3,10]:check(m)
