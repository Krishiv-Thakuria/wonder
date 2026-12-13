"""Two-state HMM benchmark fitted separately to each calibration prefix.

State j has a normal log length and a symmetric signed von Mises turn
density exp(k_j cos(theta)) / [2*pi I_0(k_j)]. Consecutive emissions are
formed along predecessor links. With missing/irregular intervals the EM
fit uses disjoint chains and filtering can use any valid backward link.
"""
import numpy as np
from scipy.special import i0e,i1e
from tracks import displacement,unit,dot

def kappa(mean):
    """Solve I1(k)/I0(k)=mean by bisection with a concentration cap."""
    lo,hi=np.full(2,-80.),np.full(2,80.)
    for _ in range(25):
        k=(lo+hi)/2
        lower=i1e(k)/i0e(k)<mean
        lo=np.where(lower,k,lo)
        hi=np.where(lower,hi,k)
    return (lo+hi)/2

def emission(obs,mu,sig,r):
    z,c=obs
    k=kappa(r)
    ell=-.5*((z[:,None]-mu)/sig)**2-np.log(sig)+c[:,None]*k-np.log(i0e(k))-abs(k)
    mx=ell.max(axis=1)
    return np.exp(ell-mx[:,None]),mx

def infer(E,starts,P):
    """Scaled forward/backward on independent chains, uniform restart."""
    n=len(E)
    a=np.empty(n)
    normal=np.empty(n)
    e0,e1=E[:,0].tolist(),E[:,1].tolist()
    aa,ba=float(P[0,0]),float(P[1,0])
    ab,bb=1-aa,1-ba
    p=.5
    for i,reset in enumerate(starts):
        q=.5 if reset else ba+(aa-ba)*p
        s=e0[i]*q
        scale=s+e1[i]*(1-q)
        p=s/scale
        a[i]=p
        normal[i]=scale
    # Backward probabilities divided by forward evidence per observation.
    B=np.ones((n,2))
    b0=b1=1.
    norms=normal.tolist()
    for i in range(n-1,0,-1):
        if starts[i]:
            b0=b1=1.
        else:
            u,v=e0[i]*b0/norms[i],e1[i]*b1/norms[i]
            b0,b1=aa*u+ab*v,ba*u+bb*v
            B[i-1]=b0,b1
    A=np.column_stack((a,1-a))
    posterior=A*B
    sel=~np.asarray(starts[1:])
    counts=(A[:-1][sel].T @ ((E*B/normal[:,None])[1:][sel]))*P
    return posterior,counts,np.log(normal).sum()

def fit(z,c,starts,steps=30):
    mu=np.quantile(z,[.25,.75])
    sig=np.full(2,max(.3,np.std(z)))
    r=np.array([-.2,.6])
    P=np.array([[.90,.10],[.10,.90]])
    last=-np.inf
    for _ in range(steps):
        E,mx=emission((z,c),mu,sig,r)
        q,pairs,ll=infer(E,starts,P)
        ll+=mx.sum()
        if abs(ll-last)<1.e-5*len(z):
            break
        last=ll
        # Mild regularization for short training prefixes.
        count=q.sum(axis=0)+1.e-10
        mu=(z@q)/count
        sig=np.sqrt(np.maximum(.04,(((z[:,None]-mu)**2)*q).sum(axis=0)/count))
        r=(c@q)/(count+1)
        pairs+=np.array([[1.,.25],[.25,1.]])
        P=pairs/pairs.sum(axis=1,keepdims=True)
    return mu,sig,r,P

def predict(tr,dt,tol,scale,anchors,gap):
    t,x=tr.time,tr.xy
    j=tr.nearest(t-dt)
    good=abs(t-t[j]-dt)<=dt*tol
    ok=good&good[j]
    d=-displacement(x,x[j])
    z=np.log(np.maximum(.01,abs(d)/scale))
    c=dot(unit(-displacement(x[j],x[j[j]])),unit(d))
    # Longest available chain first by end time. A prefix observation
    # contributes at most once to the estimate, even when links merge.
    used=np.zeros(len(t),bool)
    order=[]; starts=[]
    for i in range(len(t)//3-1,-1,-1):
        seq=[]
        while ok[i] and not used[i]:
            seq.append(i)
            used[i]=True
            i=j[i]
        if seq:
            order.extend(seq[::-1])
            starts.extend([True]+[False]*(len(seq)-1))
    if not order:
        return np.zeros(len(anchors),complex)
    mu,sig,r,P=fit(z[order],c[order],starts)
    E,_=emission((z,c),mu,sig,r)
    post=np.full(len(t),.5)
    for i in np.flatnonzero(ok):
        q=P[1,0]+(P[0,0]-P[1,0])*post[j[i]] if ok[j[i]] else .5
        prob=E[i,0]*q
        post[i]=prob/(prob+(1-q)*E[i,1])
    # Expected product of signed mean cosines from the transition kernel.
    coefficient=np.linalg.matrix_power(P*r,gap+1)@np.ones(2)
    return unit(d[anchors])*(coefficient[1]+(coefficient[0]-coefficient[1])*post[anchors])
