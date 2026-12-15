"""Test September 18 CFHT images for a common offset with trailed stellar templates."""
from cfht import *
from scipy.optimize import least_squares
from itertools import product
Y,X=np.mgrid[-13:14,-13:14]
use=np.hypot(Y,X)<=8
def getstamp(a,f):
    u,v,h=f[:3]
    i,j=np.rint([u,v]).astype(int)
    z=a[j+Y,i+X]
    return (z-np.median(z[~use]))/h,np.array([u-i,v-j])
def prepare():
    data=[]
    for name,a,sigma,f,idx,v,M,t in frames():
        if not name.startswith('27837'):continue
        lib={}
        for k,ref in zip(idx,v):
            stamp,phase=getstamp(a,ref)
            if np.max(abs(stamp[~use]))>.12:continue
            # Integrate a star along the moving target's track.
            lib[k]=np.mean([ndi.shift(stamp,(t*w-phase)[::-1],order=5) for w in np.linspace(-.45,.45,10)],axis=0)
        print(name,'reference indices',list(map(int,lib.keys())),flush=True)
        z,c=getstamp(a,f)
        data.append((z,c,M,lib,sigma/f[2]))
    return data
def templates(data,drop=-1):
    return [ndi.spline_filter(np.median([l for k,l in lib.items() if k!=drop],axis=0),order=5) for z,c,M,lib,sig in data]
def sample(p,x,y):
    return ndi.map_coordinates(p,[Y[use]+13-y,X[use]+13-x],order=5,prefilter=False)
def solve(data,templates):
    out=[]
    for z,c,M,lib,sig in data:out.extend([*c,1.,0.])
    def res(p):
        vals=[]
        for j,(z,c,M,lib,sig) in enumerate(data):
            u,v,h,b=p[4*j:4*j+4]
            im=sample(templates[j],u,v)
            if len(p)>len(out):
                x,y=p[-3:-1]@M
                im+=p[-1]*sample(templates[j],u+x,v+y)
            vals.extend((h*im+b-z[use])/np.sqrt(sig**2+.0003*np.maximum(z[use],0)))
        return np.array(vals)
    def fit(p,lo,hi):
        return least_squares(res,p,bounds=(lo,hi),loss='soft_l1',f_scale=2,max_nfev=60)
    lo=[-1.5,-1.5,.25,-.1]*len(data);hi=[1.5,1.5,2,.1]*len(data)
    one=fit(out,lo,hi)
    fits=[]
    for th in np.arange(8)*np.pi/4:
        two=fit([*one.x,.32*np.cos(th),.32*np.sin(th),.08],lo+[-1,-1,0],hi+[1,1,.5])
        fits.append(two)
    two=min(fits,key=lambda f:f.cost)
    print('frames',len(data),'improvement',round(one.cost-two.cost,3),'E N arcsec q',two.x[-3:].round(4),flush=True)
if __name__=='__main__':
    data=prepare()
    for d in data:solve([d],templates([d]))
    solve(data,templates(data))
    for k in sorted(set.union(*(set(d[3]) for d in data))):
        print('omit',k,end=' ')
        solve(data,templates(data,k))
