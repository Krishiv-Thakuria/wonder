"""Inventory individual VISTA source catalog products for infrared moving sources."""
from vst_archive import read,ROOT,time,pd,np
def all_lists():
    return read("""SELECT obs_collection, instrument_name, count(*) as n, min(t_min) as firstobs,
        max(t_max) as lastobs, min(access_estsize) as small, max(access_estsize) as big FROM ivoa.ObsCore
        WHERE dataproduct_subtype='srctbl' GROUP BY obs_collection,instrument_name""")
if __name__=='__main__':print(all_lists().sort_values('n',ascending=False).to_string(index=False))

from pathlib import Path
from sky import AS,norm,vec,EQ2ECL,lonlat
home=ROOT/'vista'
site='W91'
def lists(name='VIDEO',extra=''):
    if name not in ['VIDEO','VHS','VIKING','VVVX','VEILS','VMC']:raise ValueError(name)
    d=read(f"""SELECT dp_id,s_ra,s_dec,t_min,t_max,t_exptime,filter,s_fov,s_resolution,access_estsize,abmaglim,gal_lat
        FROM ivoa.ObsCore WHERE instrument_name='VIRCAM' AND dataproduct_subtype='srctbl' AND obs_collection='{name}' {extra}""")
    d=d.sort_values(['t_min','dp_id']).reset_index(drop=True)
    d['mjd']=(d.t_min+d.t_max)/2.
    d['day']=d.mjd.astype(int)
    d['minutes']=1440*(d.t_max-d.t_min)
    d['elat']=lonlat(vec(d.s_ra,d.s_dec)@EQ2ECL.T)[1]
    return d
def describe(d):
    print(d.head(2).to_string(index=False))
    print(d.groupby('filter').agg(n=('mjd','size'),nights=('day','nunique'),mb=('access_estsize','median'),fov=('s_fov','median'),minutes=('minutes','median'),mag=('abmaglim','median')).round(3))
    print(d.groupby(np.round(d.s_ra/8)*8).agg(n=('mjd','size'),nights=('day','nunique'),elat=('elat','median'),low=('day','min'),high=('day','max')).round(2).head(22))
