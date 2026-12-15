"""Test for repeated anonymous Subaru detections in the COSMOS field."""
from daily_moon import *
from arc_nodes import limited
from itertools import combinations
def source():
    p=np.fromfile(root/'added.bin',dtype=dtype)
    b=pd.DataFrame(p[(p['code']==b'T09')&(abs(p['ra']-150.)<1.3)&(abs(p['dec']-2.)<1.3)])
    for k in ['name','code','band']:b[k]=b[k].str.decode('ascii').str.strip()
    return b.sort_values('mjd').reset_index(drop=True)
def model(a,r=45.,free=False,epoch=None):
    f=Fit(a.mjd,a.code,a.ra,a.dec,.15,epoch=epoch,limits=(56900.,58000.))
    x=f.initial(r) if np.isscalar(r) else r
    return f.solve(x) if free else limited(f,x)
