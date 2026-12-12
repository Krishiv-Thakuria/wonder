"""Local differential corrections in the ICRS, units of au and TDB days."""
from screen import cache, np, Time, get_body_barycentric
from astropy.coordinates import EarthLocation
from astropy import units as u
from scipy.spatial.transform import Rotation
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
import urllib.request

EPOCH=2459779.5
GM=.01720209895**2
C=173.144632674240
AS=180*3600/np.pi
PLANETS={'mercury':6023600,'venus':408523.72,'earth':332946.05,'moon':27068700,'mars':3098703.6,'jupiter':1047.3486,'saturn':3497.898,'uranus':22902.98,'neptune':19412.24}
OBL=Rotation.from_euler('x',23.439291111,degrees=True)

def initial(s):
    a,e,i,node,peri,ma=[float(s[k]) for k in ['a','e','i','om','w','ma']]
    assert float(s['epoch'])==EPOCH
    m=np.deg2rad(ma); E=m
    for _ in range(15):E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    p=np.array([np.cos(E)-e,np.sin(E)*np.sqrt(1-e*e),0.])*a
    v=np.array([-np.sin(E),np.cos(E)*np.sqrt(1-e*e),0.])*np.sqrt(GM/a)/(1-e*np.cos(E))
    rot=OBL*Rotation.from_euler('ZXZ',[node,i,peri],degrees=True)
    return rot.apply([p,v]).ravel()

def elements(state):
    p,v=OBL.inv().apply(state.reshape(2,3)); h=np.cross(p,v);n=np.cross([0,0,1],h);n/=np.linalg.norm(n);h/=np.linalg.norm(h)
    ev=np.cross(v,np.cross(p,v))/GM-p/np.linalg.norm(p);e=np.linalg.norm(ev);a=1/(2/np.linalg.norm(p)-v@v/GM)
    node=np.arctan2(n[1],n[0]);i=np.arccos(h[2]);peri=np.arctan2(np.cross(n,ev)@h,n@ev)
    E=np.arctan2(p@v/np.sqrt(GM*a),1-np.linalg.norm(p)/a);M=E-e*np.sin(E)
    return np.array([a,e,*np.rad2deg([i,node,peri,M])%360])

def station_xyz(codes):
    path=cache/'stations.html'
    if not path.exists():
        with urllib.request.urlopen('https://minorplanetcenter.net/iau/lists/ObsCodes.html',timeout=30) as r:path.write_bytes(r.read())
    pos={}
    for line in path.read_text().splitlines():
        if line[:3] in codes:
            lon=np.deg2rad(float(line[4:13])); r=float(line[13:21]);z=float(line[21:30]);pos[line[:3]]=np.array([r*np.cos(lon),r*np.sin(lon),z])*6378137
    return np.array([pos[k] for k in codes])

def offset(a,b):
    d=(np.asarray(a)-np.asarray(b))*3600
    d[...,0]*=np.cos(np.deg2rad(np.asarray(b)[...,1]));return d

def sky(d):return np.column_stack((np.arctan2(d[:,1],d[:,0])%(2*np.pi),np.arctan2(d[:,2],np.hypot(d[:,0],d[:,1]))))*180/np.pi

class Model:
    def __init__(self,obs):
        times=Time([r['jd'] for r in obs],format='jd',scale='utc'); self.t=times.tdb.jd-EPOCH
        loc=EarthLocation.from_geocentric(*station_xyz([r['stn'] for r in obs]).T,unit=u.m)
        self.observer=(get_body_barycentric('earth',times)-get_body_barycentric('sun',times)).xyz.to_value(u.au).T+loc.get_gcrs_posvel(times)[0].xyz.to_value(u.au).T
        grid=np.arange(min(-1,np.floor(min(self.t))-1),max(1,np.ceil(max(self.t))+1)+.125,.125)
        epochs=Time(grid+EPOCH,format='jd',scale='tdb');sun=get_body_barycentric('sun',epochs)
        self.sun=CubicSpline(grid,sun.xyz.to_value(u.au).T)
        self.planets=CubicSpline(grid,np.stack([(get_body_barycentric(k,epochs)-sun).xyz.to_value(u.au).T for k in PLANETS],axis=1))
        self.mu=GM/np.array(list(PLANETS.values()))
    def rhs(self,t,s):
        r=s[:3];p=self.planets(t);d=p-r
        acc=-GM*r/np.linalg.norm(r)**3+self.mu@(d/np.sum(d*d,axis=1)[:,None]**1.5-p/np.sum(p*p,axis=1)[:,None]**1.5)
        return np.concatenate((s[3:],acc))
    def predict(self,state):
        solutions=[solve_ivp(self.rhs,(0,end),state,method='DOP853',dense_output=True,atol=1e-14,rtol=1e-12).sol for end in [min(-.1,min(self.t)-.1),max(.1,max(self.t)+.1)]]
        tx=self.t.copy()
        for _ in range(4):
            p=np.empty_like(self.observer)
            for k in (0,1):
                m=(tx>=0)==k
                if m.any():p[m]=solutions[k](tx[m])[:3].T
            d=p-self.observer+self.sun(tx)-self.sun(self.t)
            tx=self.t-np.linalg.norm(d,axis=1)/C
        return sky(d)
    def jac(self,s):
        step=np.array([1.e-7]*3+[1.e-8]*3)
        return np.stack([offset(self.predict(s+ds),self.predict(s-ds))/(2*h) for h,ds in zip(step,np.diag(step))],axis=-1)
    def fit(self,seed,obs):
        measured=np.array([[r['ra'],r['dec']] for r in obs]);sig=np.array([r['sigma'] for r in obs])
        def resid(x):return (offset(self.predict(x),measured)/sig[:,None]).ravel()
        def jac(x):return (self.jac(x)/sig[:,None,None]).reshape(-1,6)
        result=least_squares(resid,seed,jac=jac,loss='soft_l1',f_scale=2,x_scale='jac',max_nfev=50,ftol=1.e-9,xtol=1.e-10)
        if not result.success:raise RuntimeError(result.message)
        cov=np.linalg.inv(result.jac.T@result.jac)*max(1,result.fun@result.fun/(len(result.fun)-6))
        return result.x,cov,resid(result.x).reshape(-1,2)*sig[:,None]
