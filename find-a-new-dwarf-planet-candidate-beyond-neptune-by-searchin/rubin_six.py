"""Look for displaced point sources between the six high-cadence COSMOS nights."""
from rubin_return import *
from sky import SYSTEM,tdb,basis,observer,vec,unit,lonlat,norm,AS,dot,C
from itertools import combinations

six=area/'six'
dates=[61090,61091,61094,61095,61096,61097]
def block(i):
    d=query_epoch(i,61089.,61141.)
    return d[d.utc.astype(int).isin(dates)].copy()

def independent(a):
    # Compress nearly simultaneous repeats to one measured detection.
    d=a.sort_values(['utc','measurement_id']).reset_index(drop=True)
    t=d.utc.to_numpy()
    v=vec(d.ra,d.dec)
    ij=cKDTree(v).query_pairs(.26/AS,output_type='ndarray')
    dt=abs(t[ij[:,0]]-t[ij[:,1]])
    s=d.psfflux.values/d.psffluxerr.values
    close=ij[dt<.003]
    weak=np.where(s[close[:,0]]>=s[close[:,1]],close[:,1],close[:,0])
    return d.drop(index=np.unique(weak)).reset_index(drop=True)

def prep(i,mode):
    path=six/f'{mode}-{i}'
    path.mkdir(exist_ok=True,parents=True)
    a=block(i)
    b=select(a)
    if mode=='loose':y=b[abs(b.templateflux.fillna(0))<1.4*b.psfflux]
    else:y=b[(abs(b.templateflux.fillna(0))<.67*b.psfflux)&b.V.between(17,24.35)]
    d=independent(y)
    print(i,'raw',len(a),'distinct',len(b),'retained',len(y),'nodes',len(d),d.utc.astype(int).value_counts().to_dict(),flush=True)
    return path,d,b

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tiles',nargs='*',type=int)
    a=p.parse_args()
    for i in a.tiles or range(9):
        if (ROOT/'halt').exists() or (area/'stop').exists():break
        start=time.monotonic()
        prep(i,'normal')
        if time.monotonic()-start>1:time.sleep(38)
