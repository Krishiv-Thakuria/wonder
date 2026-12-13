"""Read tracks in time order. All angles are relative to local east, positive north."""
from dataclasses import dataclass

import numpy as np
import pandas as pd

from fetch import DATA, studies, crc

HOUR=3600.
DAY=24*HOUR
RADIUS=6371008.8

def displacement(a,b):
    """Great-circle distance times initial bearing as east + i*north in metres.

    Longitudes are periodic. Arg convention: (longitude, latitude) in radians.
    """
    l1,p1=a[...,0],a[...,1]
    l2,p2=b[...,0],b[...,1]
    d=l2-l1
    x=np.sin(d)*np.cos(p2)
    y=np.cos(p1)*np.sin(p2)-np.sin(p1)*np.cos(p2)*np.cos(d)
    dot=np.sin(p1)*np.sin(p2)+np.cos(p1)*np.cos(p2)*np.cos(d)
    return RADIUS*np.arctan2(np.hypot(x,y),dot)*unit(x+1j*y)

def unit(z):
    """Unit direction, or zero for a repeated fix."""
    r=np.abs(z)
    return z/np.where(r>0,r,1)

def clip(z):
    return z/np.maximum(1,np.abs(z))

def dot(z,w):
    return np.real(np.conj(z)*w)

@dataclass
class Track:
    meta:dict
    animal:int
    time:np.ndarray
    xy:np.ndarray

    def cadence(self):
        # Approximate nominal sampling interval from only the initial third.
        dt=np.diff(self.time[:len(self.time)//3])
        bins=np.maximum(1,np.rint(dt/900))
        values,count=np.unique(bins,return_counts=True)
        return np.median(dt[bins==values[count.argmax()]])

    def nearest(self, t):
        """Indices of nearest recorded times, breaking ties toward earlier fixes."""
        k=np.clip(np.searchsorted(self.time,t),1,len(self.time)-1)
        return k-((t-self.time[k-1]) <= (self.time[k]-t))

def tracks(row):
    path=DATA/(row['id']+'.csv')
    if crc(path.read_bytes())!=row['crc']:
        raise ValueError(f'Invalid copy of {path.name}')
    who='individual-local-identifier'
    cols=[who,'timestamp','location-long','location-lat']
    df=pd.read_csv(path,usecols=cols,dtype={who:str},low_memory=False)
    df['timestamp']=pd.to_datetime(df.timestamp,format='mixed',utc=True,errors='coerce')
    df=df.dropna(subset=cols)
    df=df.loc[df['location-lat'].abs().le(90)&df['location-long'].abs().le(180)]
    for i,(_,d) in enumerate(df.groupby(who,sort=True)):
        d=d.sort_values('timestamp',kind='stable').drop_duplicates('timestamp')
        if len(d)<90:
            continue
        t=d.timestamp.dt.as_unit('us').astype('int64').values/1e6
        xy=np.deg2rad(d[cols[2:]].to_numpy(float))
        yield Track(row,i,t,xy)

def series(split, allow_partial=False):
    for s in studies(split):
        if allow_partial and split=='dev' and not (DATA/(s['id']+'.csv')).exists():
            continue
        yield from tracks(s)

def windows(tr, stride=1, gap=0, history=3, tolerance=.2):
    """Return anchors and index vectors for comparable steps without interpolation.

    Anchor i is the most recently observed fix. Predict the step from i+gap
    nominal intervals to i+gap+stride. Positive gap separates the fixes used
    for the response from every position used for prediction.
    """
    t=tr.time
    dt=tr.cadence()*stride
    if dt<=0:
        raise ValueError("Nonpositive cadence")
    anchors=np.arange(len(t))
    offsets=np.r_[np.arange(-history,1),gap,gap+1]
    want=t[:,None]+offsets*dt
    ix=tr.nearest(want)
    ok=np.all(abs(t[ix]-want)<=dt*tolerance,axis=1)
    ok &= np.all(abs(np.diff(t[ix],axis=1)-np.diff(offsets)*dt)<=dt*tolerance,axis=1)
    return ix[ok,:-2],ix[ok,-2:],anchors[ok],dt
