"""Conditional dynamical check. No PS1 or DECam information used.
Use REBOUND 4.6.0 and DE440s. Time in days, distance in au, masses in GM.
"""
import argparse,time
import numpy as np
import rebound
from sky import DATA,AU,DAY0,EQ2ECL,kernel,norm,dot,unit,vec,basis,tdb,observer,AS
from orbit import Fit,gm
from ps1 import model

def conditioned():
    f=model()
    cp=np.load(DATA/'cfht23.npz')
    t=np.array([float(cp['t'])])
    u,J,_=f.evaluate(f.state,tdb(t),observer(t,'T14'))
    A=AS*basis(u[0])[:2]@J[0]
    K=f.cov@A.T@np.linalg.inv(A@f.cov@A.T+np.eye(2)*.1**2)
    return f.state+K@cp['delta'], f.cov-K@A@f.cov

def simulation(clones,dt):
    sim=rebound.Simulation()
    sim.G=1.
    y=np.array([np.concatenate(kernel()[0,i].compute_and_differentiate(DAY0,60860.))/AU for i in [10,1,2,3,4,5,6,7,8]])
    y[0]=np.average(y[:5],weights=gm[:5],axis=0)
    weights=np.r_[gm[:5].sum(),gm[5:9],np.zeros(len(clones))]
    for m,state in zip(weights,np.vstack([y[0],y[5:],clones])):
        x,y0,z,vx,vy,vz=(state.reshape(2,3)@EQ2ECL.T).ravel()
        sim.add(m=m,x=x,y=y0,z=z,vx=vx,vy=vy,vz=vz)
    sim.N_active=5
    sim.testparticle_type=0
    sim.move_to_com()
    sim.integrator='whfast'
    sim.dt=dt
    sim.ri_whfast.safe_mode=0
    sim.ri_whfast.keep_unsynchronized=1
    return sim

def angles(y):
    # Barycentric osculating elements. For Neptune use relative motion of
    # Neptune and the inner barycentre with the total mass parameter.
    r,v=y[:,:3],y[:,3:]
    h=np.cross(r,v)
    n=unit(np.cross([0,0,1],h))
    mu=gm[:9].sum()
    ev=np.cross(v,h)/mu-unit(r)
    e=norm(ev)
    a=1/(2/norm(r)-dot(v,v)/mu)
    inc=np.arccos(unit(h)[:,2])
    node=np.arctan2(n[:,1],n[:,0])
    peri=node+np.arctan2(dot(np.cross(n,ev),unit(h)),dot(n,ev))
    E=np.arctan2(dot(r,v)/np.sqrt(mu*a),1-norm(r)/a)
    lam=peri+E-e*np.sin(E)
    phi=6*lam[1:]-lam[0]-5*peri[1:]
    arg=peri[1:]-node[1:]
    return np.stack([a[1:],a[1:]*(1-e[1:]),np.rad2deg(inc[1:]),
                     np.rad2deg(phi)%360,np.rad2deg(phi+2*arg)%360,
                     np.rad2deg(phi+4*arg)%360,np.rad2deg(arg)%360],-1)

def integrate(n,years,dt,tag):
    state,cov=conditioned()
    sample=np.random.default_rng(2713).multivariate_normal(state,cov,n,method='cholesky')
    sim=simulation(np.vstack([state,sample]),dt)
    initial=sim.energy()
    y=np.empty((sim.N,6))
    duration=abs(years)
    times=np.linspace(0,years*365.25,int(duration/250)+1)
    series=np.empty((len(times),n+1,7))
    start=time.monotonic()
    energy=[]
    for k,t in enumerate(times):
        if k: sim.integrate(t,exact_finish_time=0)
        sim.synchronize()
        sim.serialize_particle_data(xyzvxvyvz=y)
        series[k]=angles(y[4:])
        times[k]=sim.t
        if k%400==0:
            energy.append(sim.energy()/initial-1)
            print(k,'yr',round(sim.t/365.25),'sec',round(time.monotonic()-start,1),'a q i and angles',series[k,0].round(3),flush=True)
    np.savez(DATA/(tag+'.npz'),years=times/365.25,series=series,energy=energy)
    report(tag)

def report(tag):
    d=np.load(DATA/(tag+'.npz'))
    y=d['series']
    print('samples',y.shape,'last yr',d['years'][-1],'max checked |dE/E|',abs(d['energy']).max())
    print('a q i minima',y[:,:,:3].min((0,1)),'maxima',y[:,:,:3].max((0,1)))
    for j in [3,4,5,6]:
        angle=y[:,:,j]
        s=np.sort(angle,axis=0)
        gap=np.diff(np.vstack([s,s[0]+360]),axis=0).max(axis=0)
        width=np.ptp(np.unwrap(angle,axis=0,period=360),axis=0)
        print('angle',j,'unwrapped span <360',sum(width<360),'nominal gap, span',gap[0],width[0],
              'gap range',gap.min(),gap.max(),'span range',width.min(),width.max())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=100)
    p.add_argument('--years',type=int,default=10000000)
    p.add_argument('--dt',type=float,default=120.)
    p.add_argument('--tag',default='clones')
    p.add_argument('--report',action='store_true')
    o=p.parse_args()
    if o.report:report(o.tag)
    else:integrate(o.n,o.years,o.dt,o.tag)
