"""Predict geocentric discovery-control trajectories from osculating orbits."""
from tess_access import *
from proximity import Catalog,state
from sky import AS,earth,norm,unit,lonlat,C,vec
from orbit import Gravity

# Midpoint estimates in TDB MJD, used only for placing cutouts.
cases={'Eris':(3,58395.),'Sedna':(5,58449.),'2022 TW58':(7,58505.),'2017 HT119':(12,58640.)}


def geocentric(name,t):
    cat=Catalog()
    j=np.flatnonzero(np.char.find(cat.name,name)>=0).item()
    y=state(cat,j)
    a,b=min(t.min()-5,cat.t[j]),max(t.max()+5,cat.t[j])
    at=Gravity(a,b).integrate(y,cat.t[j],a,b)
    o=earth(t)
    te=t
    for _ in range(4):
        v=at(te)[:,:3]-o
        te=t-norm(v)/C
    return v


def point(name):
    s,t=cases[name]
    u=geocentric(name,t+np.array([-13.,0.,13.]))
    ra,dec=lonlat(u)
    print(name,s,'range',norm(u)[1],'ra',ra,'dec',dec,'pixels',np.ptp(unit(u),axis=0).dot(np.ones(3))*AS/21.,flush=True)
    return round(float(ra[1]),5),round(float(dec[1]),5),s


if __name__=='__main__':
    for name in cases:point(name)
