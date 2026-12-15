"""Conditional two-epoch orbit feasibility. This cannot identify a unique orbit."""
import numpy as np
from scipy.stats import qmc
import sys
AU=149597870.7
MAS=206264806.247
D1,D2=39.72424*AU,39.50388*AU
DT=(60621.314-59919.598)*86400-(D2-D1)/299792.458
def axes(ra,dec):
    a,d=np.deg2rad([ra,dec])
    return np.array([[-np.sin(a),np.cos(a),0],[-np.cos(a)*np.sin(d),-np.sin(a)*np.sin(d),np.cos(d)],[np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)]])
rot=axes(333.75796,22.26276)@axes(330.82005,20.98300).T
def solve(u,ecc):
    # Model 2022 projected offsets with bounded perturbations, then draw depth,
    # direction in the tangent plane, GM, eccentricity and eccentric anomaly.
    x=(-24+(u[:,0]-.5)*40)*D1/MAS
    y=(-241+(u[:,1]-.5)*40)*D1/MAS
    z=(u[:,2]-.5)*30000
    r=np.stack([x,y,z],axis=1)
    rad=np.linalg.norm(r,axis=1)
    er=r/rad[:,None]
    east=np.stack([-y,x,np.zeros_like(x)],axis=1)/np.hypot(x,y)[:,None]
    other=np.cross(er,east)
    ang=2*np.pi*u[:,3,None]
    et=east*np.cos(ang)+other*np.sin(ang)
    mass=10**(19+u[:,4])
    gm=mass*6.67430e-20
    e=ecc*u[:,5]
    E0=2*np.pi*u[:,6]
    a=rad/(1-e*np.cos(E0))
    n=np.sqrt(gm/a**3)
    root=np.sqrt(1-e*e)
    cf=(np.cos(E0)-e)/(1-e*np.cos(E0))
    sf=root*np.sin(E0)/(1-e*np.cos(E0))
    P=er*cf[:,None]-et*sf[:,None]
    Q=er*sf[:,None]+et*cf[:,None]
    M=E0-e*np.sin(E0)+n*DT
    E=M.copy()
    for _ in range(6):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    assert np.abs(E-e*np.sin(E)-M).max()<1e-9
    def state(E):
        r=a[:,None]*((np.cos(E)-e)[:,None]*P+(root*np.sin(E))[:,None]*Q)
        v=(a*n/(1-e*np.cos(E)))[:,None]*(-np.sin(E)[:,None]*P+(root*np.cos(E))[:,None]*Q)
        return r,v
    r0,v0=state(E0);r1,v1=state(E)
    assert np.max(abs(r0-r))<1e-6
    assert np.allclose(.5*np.sum(v1*v1,axis=1)-gm/np.linalg.norm(r1,axis=1),-gm/(2*a))
    sep1=(r1@rot.T)[:,:2]*MAS/D2
    delta=np.linalg.norm(sep1-[74,202],axis=1)
    travel=(v1@rot.T)[:,:2]*MAS/D2*(.26206*86400)
    return np.column_stack([delta,mass/1e19,a,e,2*np.pi/n/86400,r0,v0,sep1,travel])
def study(power,ecc):
    gen=qmc.Sobol(d=7,seed=444030)
    kept=[]
    for b in range(2**(power-16)):
        res=solve(gen.random(65536),ecc)
        kept.append(res[res[:,0]<25])
        if b%128==127:print('blocks',b+1,flush=True)
    v=np.concatenate(kept)
    print('accepted',ecc,len(v),'of',2**power)
    print('mass/1e19 kg, a km, e, P d, drift east/north mas',np.quantile(v[:,[1,2,3,4,13,14]],[.05,.5,.95],axis=0))
    for lo,hi in [(10,25),(25,40),(40,60),(60,100)]:
        w=v[(v[:,4]>=lo)&(v[:,4]<hi)]
        if len(w):print('example',w[w[:,0].argmin()])
    np.savez_compressed('orbit'+str(ecc)+'.npz',models=v)
if __name__=='__main__':
    for e in [0.,.4]:study(int(sys.argv[1]),e)
