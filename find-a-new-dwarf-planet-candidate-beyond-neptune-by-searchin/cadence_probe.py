"""Count omitted visits below the old cadence floor or rate significance."""
from sky import rows,stations
from tracks import load
import numpy as np,pandas as pd

def count():
    a=rows()
    ix=np.lexsort((a['mjd'],a['code'],a['name']))
    mjd=a['mjd'][ix]
    split=np.diff(mjd)>.5
    for key in ['code','name']:
        c=a[key][ix]
        split|=c[1:]!=c[:-1]
    first=np.r_[0,np.flatnonzero(split)+1]
    last=np.r_[first[1:]-1,len(ix)-1]
    dt=24*(mjd[last]-mjd[first])
    sel=(dt>.01)&(dt<=.06)&(mjd[first]>48000)
    x,y=a[ix[first[sel]]],a[ix[last[sel]]]
    motion=np.hypot(((x['ra']-y['ra']+180)%360-180)*np.cos(np.deg2rad(x['dec'])),x['dec']-y['dec'])*3600.
    use=(motion<1.5+8*dt[sel])&((x['mag']>0)|(y['mag']>0))
    print('new',sum(sel),sum(use),pd.Series(x['code'][use].astype(str)).value_counts().head(20))
    d,_=load()
    print('older faint motion',d.query("hours>.12 and signif<=.5 and mag>0 and rms<.4 and code!='333'").code.value_counts().head(20))
if __name__=='__main__':count()
