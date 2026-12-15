"""Survey hyperbolic transfers through two projected positions.

Use the dimensionless Lambert formulation of Izzo (2015),
https://doi.org/10.1007/s10569-014-9587-y . No solar tide in this screen.
"""
from alternatives import *
def norm(a):return np.sqrt((a*a).sum(axis=-1))
def vec(x):return x[:,None]
def transfer(r1,r2,gm,sign):
    a,b=norm(r1),norm(r2)
    c=norm(r2-r1)
    s=(a+b+c)/2
    lam=sign*np.sqrt(np.maximum(0,1-c/s))
    T=DT*np.sqrt(2*gm/s**3)
    ix=np.flatnonzero(T<2*(1-lam**3)/3)
    r1,r2,gm,a,b,c,s,lam,T=[z[ix] for z in (r1,r2,gm,a,b,c,s,lam,T)]
    lo=np.ones(len(ix))
    hi=2+4/T
    for _ in range(52):
        x=(lo+hi)*.5
        u=np.sqrt(x*x-1)
        y=np.sqrt(1+(lam*u)**2)
        psi=np.arcsinh((y-lam*x)*u)
        tof=(x-lam*y-psi/u)/u**2
        lo=np.where(tof>T,x,lo)
        hi=np.where(tof<=T,x,hi)
    if len(ix):assert np.max(abs(tof/T-1))<.0001
    gamma=np.sqrt(gm*s/2)
    rho=(a-b)/c
    vr=gamma*((lam*y-x)-rho*(lam*y+x))/a
    vt=gamma*np.sqrt(np.maximum(0,1-rho*rho))*(y+lam*x)/a
    er=r1/vec(a)
    tangent=np.cross(np.cross(er,r2),er)
    et=sign*tangent/vec(norm(tangent))
    vel=vec(vr)*er+vec(vt)*et
    # Positive magnitude of hyperbolic semimajor axis.
    A=s/(2*(x*x-1))
    e=np.sqrt(1+(a*vt)**2/(gm*A))
    rp=(a*vt)**2/(gm*(1+e))
    return ix,vel,A,e,rp
def propagate_hyp(r,v,gm,A,e,dt):
    # Hyperbolic Kepler equation, solved by monotone bisection.
    H0=np.arcsinh((r*v).sum(axis=1)/(e*np.sqrt(gm*A)))
    n=np.sqrt(gm/A**3)
    M=e*np.sinh(H0)-H0+dt*n
    lo=np.arcsinh(abs(M)/e)
    hi=lo+3
    for _ in range(50):
        h=(lo+hi)*.5
        z=e*np.sinh(h)-h
        lo=np.where(z<abs(M),h,lo)
        hi=np.where(z>=abs(M),h,hi)
    d=np.sign(M)*h-H0
    f=1-A/norm(r)*(np.cosh(d)-1)
    g=dt-(np.sinh(d)-d)/n
    return vec(f)*r+vec(g)*v
def batch(u,check=False):
    # Independent depths plus a denser sample of nearly parallel paths.
    z1=(2*u[:,0]-1)*3e6
    z2=np.where(u[:,1]<.5,(4*u[:,1]-1)*3e6,z1+(4*u[:,1]-3)*2e5)
    gm=.66743*10**u[:,2]
    p1=[-24.458,-240.506]+(u[:,3:5]-.5)*40
    p2=[73.718,201.613]+(u[:,5:7]-.5)*50
    r1=np.c_[p1*vec(D1+z1)/MAS,z1]
    r2=np.c_[p2*vec(D2+z2)/MAS,z2]@rot
    for sign in (1,-1):
        ix,v,A,e,rp=transfer(r1,r2,gm,sign)
        valid=rp>300
        i=ix[valid]
        v,A,e,rp=[z[valid] for z in (v,A,e,rp)]
        if check and len(i):
            pred=propagate_hyp(r1[i],v,gm[i],A,e,DT)
            print('max endpoint mismatch km',np.max(norm(pred-r2[i])))
            assert np.max(norm(pred-r2[i]))<.1
        def sky(dt,mat,dist):
            p=propagate_hyp(r1[i],v,gm[i],A,e,dt)@mat.T
            return p[:,:2]*vec(MAS/(dist+p[:,2]))
        j=sky(tj,jmat,dj)
        err=norm(j-[-53,-229])
        sel=err<3000
        k=i[sel]
        aug=sky(augt,augm,augd)[sel] if len(k) else np.empty((0,2))
        yield sign,len(ix),len(i),np.column_stack([err[sel],gm[k],z1[k],z2[k],v[sel]*1000,rp[sel],j[sel],aug,p1[k],p2[k]])
def scan(power):
    gen=qmc.Sobol(d=7,seed=160420)
    kept={1:[],-1:[]};counts={1:np.zeros(2,int),-1:np.zeros(2,int)}
    for j in range(2**(power-15)):
        for s,n,m,rows in batch(gen.random(32768),j==0):
            counts[s]+=[n,m];kept[s].append(rows)
        if j%32==31:print('blocks',j+1,flush=True)
    for s in [1,-1]:
        a=np.concatenate(kept[s])
        print('direction',s,'hyperbolic and outside body',counts[s],'near June',len(a))
        for tol in [100,300,1000,3000]:
            b=a[a[:,0]<tol]
            if len(b):print('June tol',tol,len(b),'Aug sep',np.percentile(norm(b[:,10:12]),[0,50,100]))
        if len(a):print('closest',a[a[:,0].argmin()])
        np.savez_compressed(f'hyp{s}.npz',models=a)
if __name__=='__main__':scan(int(sys.argv[1]))
