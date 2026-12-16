"""Sensitivity of the two-epoch rate equations, before sky, flux or significance cuts."""
from rubin_decacross import *
from sky import EQ2ECL
rng=np.random.default_rng(39)
n=3000
r=np.exp(rng.uniform(np.log(34),np.log(180),n))
u=unit(rng.normal(size=(n,3)))
p=unit(np.cross(EQ2ECL[2],u))
q=unit(np.cross(p,u))
angle=rng.uniform(-.9,.9,n)
s=rng.uniform(.61,1.18,n)
v=np.sqrt(SYSTEM/r)[:,None]*(s[:,None]*(p*np.cos(angle[:,None])+q*np.sin(angle[:,None]))+rng.uniform(-.44,.44,n)[:,None]*u)
state=np.c_[r[:,None]*u,v]
epoch=57500
def h(code,t,sigma):
 def point(dt):
    at=t+dt
    dy=tdb(at)-epoch
    obs=observer(at,code,True)
    for _ in range(3):
        d=drift(state,dy)-obs
        dy=tdb(at)-epoch-norm(d)/C
    return d
 d=point(0.)
 u=unit(d)
 w=(unit(point(.002))-unit(point(-.002)))/.096*AS
 vel=np.einsum("nij,nj->ni",basis(u)[:,:2],w)
 if sigma:
    vel+=rng.normal(size=vel.shape)*float(sigma)
 ra,dec=lonlat(d)
 return Bundle(pd.DataFrame(dict(mjd=t,ra=ra,dec=dec,V=4.55+10*np.log10(norm(d)),vx=vel[:,0],vy=vel[:,1],err=max(.07,sigma))),code)
dates=[rng.uniform(56200.,58700.,n),rng.uniform(61090.,61330.,n)]
j=np.arange(n)
for noise in (0.,.07,.18,.33):
 a=h("W84",dates[0],noise)
 b=h("X05",dates[1],noise)
 z=match(a,b,j,j)
 e=norm(z[statecols[:3]].to_numpy()-drift(state[z.decam],z.epoch.to_numpy()-epoch))
 print(noise,len(z),n,"fraction",len(z)/n,"error",np.quantile(e,[0,.1,.5,.9,.99]),"loss",z.rate1.max(),z.rate2.max())
