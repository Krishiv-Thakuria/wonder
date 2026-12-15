"""Look for unbound transfers hidden at all three ground-based dates.

Only upper limits on projected radius enter for the Gemini dates.
"""
from september import *
from scipy.optimize import minimize
from fast_tides import fast
def eval_state(x):
    gm=.66743*x[0]
    p1=x[5:7]*100
    state=x[1:5]
    z=x[1]*1e6
    energy=.5*np.sum(x[2:5]**2)-gm*1e6/np.hypot(z,norm(p1)*(D1+z)/MAS)
    def point(t,m,d):return fast(state,gm,t,m,d,offset=p1)
    try:
        web=point(DT,rot,D2)
        jun=point(tj,jmat,dj)
        aug=point(augt,augm,augd)
        sep=point(delta,mat,dist)
        return np.r_[energy,web,jun,aug,sep]
    except (ValueError,AssertionError):return np.r_[-1,np.ones(8)*1e6]
def seeding(sign,count):
    a=np.load(f'hyp{sign}.npz')['models']
    q=np.maximum(norm(a[:,8:10]),norm(a[:,10:12]))
    a=a[q<1500]
    r=np.c_[a[:,12:14]*vec(D1+a[:,2])/MAS,a[:,2]]
    v=a[:,4:7]/1000
    gm=a[:,1]
    A=1/(norm(v)**2/gm-2/norm(r))
    e=1+a[:,7]/A
    p=propagate_hyp(r,v,gm,A,e,delta)@mat.T
    s=norm(p[:,:2])*MAS/(dist+p[:,2])
    metric=np.maximum(np.maximum(norm(a[:,8:10]),norm(a[:,10:12]))/500,s/250)
    order=np.argsort(metric)
    seeds=[]
    for j in order:
        x=np.r_[gm[j]/.66743,a[j,2]/1e6,a[j,4:7],a[j,12:14]/100]
        if all(norm((x-b)[:5]/[1,.1,.1,.1,.5])>.45 for b in seeds):
            seeds.append(x)
            if len(seeds)==count:break
    return seeds
def run(count,mass,limit):
    for sign in [1,-1]:
        for j,x0 in enumerate(seeding(sign,count)):
            # Cache recent finite-difference probes shared by objective and constraints.
            from functools import lru_cache
            @lru_cache(256)
            def get(t):return eval_state(np.array(t))
            def obj(x):return norm(get(tuple(x))[7:9])/250
            def cons(x):
                v=get(tuple(x));w=(v[1:3]-[73.718,201.613])/25
                return np.r_[v[0],1-w,1+w,1-norm(v[3:5])/limit,1-norm(v[5:7])/limit]
            bounds=[(mass,10),(-3,3),(-100,100),(-100,100),(-100,100),(-.44458,-.04458),(-2.60506,-2.20506)]
            # First bring the three observations close, using the two-body state
            # as a seed while adjusting depth and velocity for solar gravity.
            z=x0.copy()
            z[0]=max(mass,z[0])
            def start(u):
                z[1:5]=u
                v=get(tuple(z))
                return np.r_[v[1:3]-[73.718,201.613],v[3:5]*.05,v[5:7]*.05,100*min(v[0],0)]
            if j%2==0:
                z[1:5]=least_squares(start,x0[1:5],max_nfev=40,diff_step=1e-6).x
            res=minimize(obj,z,method='SLSQP',bounds=bounds,constraints=[dict(type='ineq',fun=cons)],options=dict(maxiter=120,ftol=1e-7,eps=1e-7))
            vals=get(tuple(res.x))
            print(sign,j,res.status,round(cons(res.x).min(),6),round(250*res.fun,5),*np.round(res.x,9),*np.round(vals,6),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]))
