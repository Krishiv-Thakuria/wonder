"""Test all close pairs after splitting the Gaia DR4 unidentified bundles."""
from gaia_unmatched import *
from scipy.spatial import cKDTree
from sky import vec,AS,basis,norm,dot,unit,lonlat,SYSTEM,tdb
from pathlib import Path

saved=Path('measurements')


def reduce(d):
    # Combine CCD strips to one sightline per transit. Average unit vectors
    # to avoid a discontinuity at RA zero. Avoid claiming sub-pixel astrometry.
    d=d.copy()
    d[['ux','uy','uz']]=vec(d.ra,d.dec)
    g=d.groupby(['source_id','transit_id'])
    cols=['epoch_utc','ux','uy','uz','x_gaia','y_gaia','z_gaia']
    a=g[cols].mean()
    a['n']=g.size()
    a['mag']=g.g_mag.median()
    a['name']=g.denomination.first()
    a['mjd']=a.epoch_utc+55197.
    a['ra'],a['dec']=lonlat(a[['ux','uy','uz']].values)
    return a.drop(columns=['epoch_utc','ux','uy','uz']).reset_index().sort_values('mjd').reset_index(drop=True)


def inspect(x):
    t=tdb(x.mjd.values)
    u=vec(x.ra,x.dec)
    o=x[['x_gaia','y_gaia','z_gaia']].values
    n=x.source_id.values
    # Link any two transits within 10 days with no bundle membership cut.
    # 8 arcsec/h plus 4 arcsec covers the fast end near 30 au.
    i,j=cKDTree(u).query_pairs(1924/AS,output_type='ndarray').T
    dt=t[j]-t[i]
    sep=AS*norm(u[j]-u[i])
    q=(dt>.01)&(dt<10)&(sep<192*dt+4)
    a,b=i[q],j[q]
    print('transits',len(x),'bundle counts',x.source_id.nunique(),'nearby',len(a),'same',sum(n[a]==n[b]))
    g=x.groupby('source_id')
    first,last=g.head(1).sort_values('source_id'),g.tail(1).sort_values('source_id')
    ii,jj=first.index.to_numpy(),last.index.to_numpy()
    z=jj!=ii
    rate=norm(u[jj[z]]-u[ii[z]])*AS/((t[jj[z]]-t[ii[z]])*24)
    print('multitransit',len(rate),'first to last rates',np.round(np.percentile(rate,[0,1,50,99,100]),4))
    if not len(a):return pd.DataFrame()
    # Any bound solution has transverse orbital displacement less than
    # escape speed times interval. Include a positional error allowance.
    B=basis(u[a])
    d=np.einsum('nij,nj->ni',B,u[b])
    h=d[:,:2]/d[:,2:]
    obs=np.einsum('nij,nj->ni',B[:,:2],o[b]-o[a])
    delta=(t[b]-t[a])
    def envelope(start):
        radii=np.geomspace(start,410.,1200)
        loss=norm(h[:,None,:]+obs[:,None,:]/radii[None,:,None])*AS
        speed=np.sqrt(2*SYSTEM/(radii-1.1))
        excess=loss-1.03*speed[None,:]*delta[:,None]*AS/radii
        return np.min(excess,axis=1)
    r=pd.DataFrame(dict(i=a,j=b,same=n[a]==n[b],hours=delta*24,distance=sep[q],rate=sep[q]/(24*delta),
        miss28=envelope(28.),miss40=envelope(40.),miss65=envelope(65.)))
    for k in ('miss28','miss40','miss65'):
        print(k,[(rad,len(r[r[k]<rad]),sum(r[r[k]<rad].same)) for rad in (.6,1.,2.,3.)])
    return r.sort_values('miss28')


def read(control,freeze=False):
    path=saved/('gaia4-known.csv' if control else 'gaia4-transits.csv')
    if freeze:
        u=reduce(data(control))
        if not control:assert len(u)==3670 and u.n.sum()==20909
        u.to_csv(path,index=False)
    return pd.read_csv(path)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--control',action='store_true')
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    d=read(a.control,a.freeze)
    r=inspect(d)
    print(r.head(12).round(3).to_string(index=False))
