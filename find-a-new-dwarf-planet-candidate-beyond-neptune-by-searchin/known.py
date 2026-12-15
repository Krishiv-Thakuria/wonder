"""MPC Distant.txt screening ephemerides and full-ITF path intersections."""
import numpy as np
import pandas as pd
import datetime as dt
from astropy.time import Time
from sky import DATA,AS,DAY0,MU,C,EQ2ECL,AU,vec,unit,tdb,planet,observer,rows,norm,kernel,lonlat,basis,stations
from orbit import Gravity
def epoch(code):
    year=int(code[0],36)*100+int(code[1:3])
    return (dt.date(year,int(code[3],36),int(code[4],36))-dt.date(1858,11,17)).days

class Catalog:
    def __init__(self,folder=DATA):
        fields=[]
        names=[]
        for l in (folder/'Distant.txt').read_text().splitlines():
            if len(l)<103: continue
            fields.append([epoch(l[20:25])]+[float(l[i:j]) for i,j in [(26,35),(37,46),(48,57),(59,68),(70,79),(80,91),(92,103)]])
            names.append(l[166:194].strip() or l[:7].strip())
        self.name=np.asarray(names)
        self.t,m,w,node,inc,self.e,n,self.a=np.array(fields).T
        self.M,self.n,w,node,inc=np.deg2rad([m,n,w,node,inc])
        c,s=np.cos,np.sin
        P=np.column_stack([c(node),s(node),np.zeros_like(node)])
        Q=np.column_stack([-s(node)*c(inc),c(node)*c(inc),s(inc)])
        self.p=(P*c(w)[:,None]+Q*s(w)[:,None])@EQ2ECL
        self.q=(-P*s(w)[:,None]+Q*c(w)[:,None])@EQ2ECL
        x,v=kernel()[0,10].compute_and_differentiate(DAY0,self.t)
        self.S=x.T/AU
        self.V=v.T/AU
        assert (self.e<1).all()

    def approx(self,t,o):
        """Osculating heliocentric orbits plus inertial Sun at each epoch.
        Intended to screen for proximity, not to reject uncertain short arcs."""
        te=t
        for _ in range(3):
            m=(self.M+(te-self.t)*self.n+np.pi)%(2*np.pi)-np.pi
            E=m+.85*self.e*np.sign(m)
            for i in range(12):
                change=(E-self.e*np.sin(E)-m)/(1-self.e*np.cos(E))
                E-=change
                if np.max(abs(change))<1.e-12: break
            r=self.p*(self.a*(np.cos(E)-self.e))[:,None]+self.q*(self.a*np.sqrt(1-self.e**2)*np.sin(E))[:,None]
            d=r+self.S+self.V*np.asarray(te-self.t)[:,None]-o
            te=t-norm(d)/C
        return unit(d)
    def near(self,t,code,ra,dec,n=3):
        o=observer(np.array([t]),code)[0]
        pred=self.approx(float(tdb(t)),o)
        ds=norm(pred-vec(ra,dec))*AS
        return [(self.name[i].item(),round(float(ds[i]),3)) for i in ds.argsort()[:n]]

def intersections(state,epoch):
    """Search all optical rows in the modern ITF near a trajectory.
    Account for terrestrial parallax after the coarse daily interpolation."""
    from scipy.interpolate import CubicSpline
    from sky import earth
    a=rows()
    times=np.arange(47900.,61600.)
    at=Gravity(times.min()-5,times.max()+5).integrate(state,epoch,times.min()-5,times.max()+5)
    o=earth(times)
    x=at(times)[:,:3]
    for i in range(3): x=at(times-norm(x-o)/C)[:,:3]
    path=CubicSpline(times,unit(x-o))
    found=[]
    total=0
    for k in range(0,len(a),250000):
        r=a[k:k+250000]
        r=r[(r['mjd']>=times[0])&(r['mjd']<=times[-1])]
        total+=len(r)
        coarse=norm(path(r['mjd'])-vec(r['ra'],r['dec']))*AS
        r=r[coarse<15]
        if not len(r): continue
        obs=observer(r['mjd'],r['code'])
        t=tdb(r['mjd'])
        x=at(t)[:,:3]
        for _ in range(3): x=at(t-norm(x-obs)/C)[:,:3]
        ds=norm(unit(x-obs)-vec(r['ra'],r['dec']))*AS
        for m,s in zip(r,ds):
            found.append([m['name'].decode().strip(),m['code'].decode(),m['mjd'],s])
    print('full track screen',total)
    return pd.DataFrame(found,columns=['name','code','mjd','sep'])

if __name__=='__main__':
    from recover import itf
    from alerts import dates
    from validate import positions
    cat=Catalog()
    print('orbits',len(cat.a))
    for name,t,code,ra,dec in [('CFHT16',57546.38506018,'T14',243.2392131,-8.43210996),
                               ('CFHT23',60117.269359,'T14',247.03184,-12.82078),
                               ('X05-25',60847.148,'X05',248.16367083,-14.03083333),
                               ('X05-26',Time(dates[0]).mjd,'X05',*positions()[0]),
                               ('HT119',Time('2025-07-19T04:00:00').mjd,'X05',251.520449429,-31.987296870),
                               ('TW58',Time('2026-01-01T04:00:00').mjd,'X05',125.440639633,-17.599930052)]:
        print(name,cat.near(t,code,ra,dec))
    df=intersections(np.load(DATA/'joint.npz')['state'],60860.)
    print(df.groupby(['code','name']).sep.agg(['size','min','max']).round(4))
