"""Equatorial ICRF, au, TDB days since MJD 0. Public MPC input times are UTC."""
from pathlib import Path
from functools import lru_cache
import os
import numpy as np
import erfa
from jplephem.spk import SPK
from scipy.interpolate import CubicSpline

DATA=Path(os.environ.get('SKY_DATA','data'))
AU=149597870.7
C=299792.458*86400/AU
MU=0.0002959122082855911
SYSTEM=MU*1.00134184
AS=180*3600/np.pi
DAY0=2400000.5
OBL=np.deg2rad(23.43929111)
EQ2ECL=np.array([[1,0,0],[0,np.cos(OBL),np.sin(OBL)],[0,-np.sin(OBL),np.cos(OBL)]])
dtype=np.dtype([('mjd','f8'),('ra','f8'),('dec','f8'),('mag','f4'),('name','S12'),('code','S3'),('band','S1'),('line','u4')])
assert dtype.itemsize==48

def rows():
    return np.memmap(DATA/'obs.bin',dtype=dtype,mode='r')

def norm(x):
    return np.linalg.norm(x,axis=-1)

def dot(x,y):
    return np.sum(x*y,axis=-1)

def unit(x):
    return x/norm(x)[...,None]

def vec(ra,dec):
    a,d=np.deg2rad(ra),np.deg2rad(dec)
    return np.stack([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)],-1)

def lonlat(x):
    return np.rad2deg(np.arctan2(x[...,1],x[...,0]))%360,np.rad2deg(np.arcsin(unit(x)[...,2].clip(-1,1)))

def basis(x):
    east=unit(np.cross([0,0,1],x))
    north=np.cross(x,east)
    return np.stack([east,north,x],axis=-2)

@lru_cache(None)
def kernel():
    return SPK.open(str(DATA/'de440s.bsp'))

@lru_cache(None)
def stations():
    codes={}
    for line in (DATA/'ObsCodes.html').read_text(errors='replace').splitlines():
        try:
            codes[line[:3].encode()]=(float(line[4:13]),float(line[13:21]),float(line[21:30]))
        except ValueError: pass
    return codes

def tdb(utc):
    # UTC->TAI->TT. TDB-TT periodic terms under 2 ms here.
    a,b=erfa.utctai(DAY0,np.asarray(utc))
    return (a-DAY0)+b+32.184/86400

def planet(t,id=3):
    return kernel()[0,id].compute(DAY0,np.asarray(t)).T/AU

def earth(t):
    return planet(t)+kernel()[3,399].compute(DAY0,np.asarray(t)).T/AU

@lru_cache(None)
def daily_earth():
    # Only used for initial motion screens. Includes the geocenter / EMB offset.
    t=np.arange(32500.,70001.)
    return CubicSpline(t,earth(t))

def observer(utc,code,fast=False):
    """DE440s + MPC parallax constants. UT1≈UTC, zero polar motion."""
    t=tdb(utc)
    geo=daily_earth()(t) if fast else earth(t)
    st,inv=np.unique(np.broadcast_to(code,t.shape).astype('S3'),return_inverse=True)
    l,r,h=np.array([stations().get(s,(0.,0.,0.)) for s in st])[inv.ravel()].T
    l=np.deg2rad(l)+erfa.era00(DAY0,utc)
    site=np.stack([r*np.cos(l),r*np.sin(l),h],-1)*(6378.137/AU)
    if not fast:
        site=np.einsum('...ji,...j->...i',erfa.c2i06a(DAY0,t),site)
    return geo+site

def elements(state,mu=SYSTEM):
    """Osculating barycentric ecliptic elements, incl. perihelion and eccentricity."""
    x=EQ2ECL@state[:3]
    v=EQ2ECL@state[3:]
    h=np.cross(x,v)
    n=unit(np.cross([0.,0.,1.],h))
    ev=np.cross(v,h)/mu-unit(x)
    a=1/(2/norm(x)-dot(v,v)/mu)
    e=norm(ev)
    def angle(a,b):
        return np.rad2deg(np.arctan2(dot(np.cross(a,b),unit(h)),dot(a,b)))%360
    return dict(a=a,e=e,q=dot(h,h)/mu/(1+e),inc=np.rad2deg(np.arccos(unit(h)[2])),
                node=lonlat(n)[0],argperi=angle(n,ev),nu=angle(ev,x),r=norm(x))

def drift(state,dt,mu=SYSTEM):
    """Exact elliptic two-body f,g propagation in Cartesian coordinates.
    Supports ensembles using NumPy broadcasting. Requires negative energy."""
    r,v=state[...,:3],state[...,3:]
    r0=norm(r)
    a=1/(2/r0-dot(v,v)/mu)
    if np.any(a<=0): raise ValueError('unbound')
    n=np.sqrt(mu/a**3)
    ec=1-r0/a
    es=dot(r,v)/np.sqrt(mu*a)
    m=dt*n
    u=m*a/r0
    for _ in range(12):
        su,cu=np.sin(u),np.cos(u)
        du=(u-ec*su+es*(1-cu)-m)/(1-ec*cu+es*su)
        u-=du
        if np.max(np.abs(du))<2e-13: break
    f=1-2*np.sin(u/2)**2*a/r0
    g=dt+(np.sin(u)-u)/n
    return r*f[...,None]+v*g[...,None]
