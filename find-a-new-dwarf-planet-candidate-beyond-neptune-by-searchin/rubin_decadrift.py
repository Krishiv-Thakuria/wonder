"""Build a common positive-alert index across the overlapping Rubin TAP cones."""
from rubin_tap import base,ROOT
from sky import vec,norm,observer,basis,AS,tdb
from scipy.spatial import cKDTree
from astropy.time import Time
import numpy as np,pandas as pd
import gzip,sys,time
out=ROOT/'decadrift'
def stop():return (ROOT/'halt').exists() or (out/'stop').exists()
def read():
    cols='measurement_id mjd ra dec psfflux psffluxerr band raerr decerr reliability isnegative isdipole ssobjectid'.split()
    parts=[]
    n=0
    for j,f in enumerate(sorted(base.glob('*.csv.gz'))):
        if stop():raise SystemExit
        if 'measurement_id' not in gzip.open(f,'rt').readline():continue
        a=pd.read_csv(f,usecols=lambda k:k in cols,low_memory=False)
        n+=len(a)
        if not len(a):continue
        if 'isdipole' not in a:a['isdipole']=False
        if 'reliability' not in a:a['reliability']=np.nan
        a=a[(a.isnegative==False)&(a.isdipole==False)&(a.psfflux>4.8*a.psffluxerr)&(a.psfflux>610)&
           a.ra.notna()&a.dec.notna()&a.band.isin(range(1,7))&a.mjd.between(60790,61700)].copy()
        if not len(a):continue
        a['tag']=a.ssobjectid.fillna(0)!=0
        a['flux']=a.psfflux
        a['snr']=a.psfflux/a.psffluxerr
        a['sig']=np.maximum(.046,3600*np.maximum(a.raerr,a.decerr).fillna(.000026)).clip(.04,.19)
        a['V']=31.4-2.5*np.log10(a.flux)+a.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
        parts.append(a[a.V.between(17.,25.2)][['measurement_id','mjd','ra','dec','band','V','sig','reliability','snr','tag']])
        if j%100==0:print('read',j,n,'passed',sum(map(len,parts)),flush=True)
    d=pd.concat(parts,ignore_index=True)
    assert d.measurement_id.dtype.kind in 'iu'
    z=d.sort_values('tag',ascending=False,kind='stable').drop_duplicates('measurement_id').sort_values(['mjd','measurement_id']).reset_index(drop=True)
    z['utc']=Time(z.mjd.to_numpy(),format='mjd',scale='tai').utc.mjd
    print('raw',n,'selected',len(d),'unique',len(z),'tagged',z.tag.sum(),z.utc.min(),z.utc.max(),flush=True)
    return z
def matches(d):
    t=d.utc.to_numpy()
    u=vec(d.ra,d.dec)
    data=[]
    count=0
    v=d.V.to_numpy()
    err=d.sig.to_numpy()
    # Unit vectors allow stars near the RA wrap to be joined.
    night=(t-.6).astype(int)
    for block in np.split(np.arange(len(t)),np.flatnonzero(np.diff(night))+1):
        if stop():raise SystemExit
        i,j=cKDTree(u[block]).query_pairs(32./AS,output_type='ndarray').T
        if not len(i):continue
        i=block[i]
        j=block[j]
        take=(t[j]-t[i]>.006)&(t[j]-t[i]<.239)
        count+=take.sum()
        i,j=i[take],j[take]
        dt=(t[j]-t[i])*24
        sep=AS*norm(u[j]-u[i])
        sig=np.maximum(.07,np.hypot(err[i],err[j]))
        use=(sep>.15)&(sep>sig*1.6)&(sep<dt*6.25+.35)&(abs(v[j]-v[i])<1.05)
        if use.any():data.append(np.stack([i[use],j[use]],axis=1))
    i,j=np.vstack(data).T
    print('close pairs',count,'broad',len(i),flush=True)
    dt=(t[j]-t[i])*24
    sep=AS*norm(u[j]-u[i])
    sig=np.maximum(.07,np.hypot(err[i],err[j]))
    center=u[i]+u[j]
    center/=norm(center)[:,None]
    from sky import lonlat
    ra,dec=lonlat(center)
    w=basis(center)[:,:2]
    motion=AS*np.einsum('nij,nj->ni',w,u[j]-u[i])/dt[:,None]
    times,ix=np.unique(np.stack([t[i],t[j]]),return_inverse=True)
    positions=observer(times,'X05')
    o=positions[ix[1]]-positions[ix[0]]
    av=AS*np.einsum('nij,nj->ni',w,o)/dt[:,None]
    best=np.full(len(i),1.e6)
    r0=np.full(len(i),0.)
    for r in np.geomspace(26.,470.,160):
        z=(norm(motion+av/r)-.0248*AS/(24*r**1.5))*dt/sig
        r0=np.where(z<best,r,r0)
        best=np.minimum(best,z)
    a=pd.DataFrame(dict(i=i,j=j,ra=ra,dec=dec,mjd=.5*(t[i]+t[j]),vx=motion[:,0],vy=motion[:,1],err=sig/dt,
                        span=dt,V=(v[i]+v[j])/2,dV=abs(v[j]-v[i]),sig=sep/sig,speederr=best,r0=r0,
                        known=d.tag.to_numpy()[i]|d.tag.to_numpy()[j]))
    a=a[best<2.35].reset_index(drop=True)
    print('velocity tested',len(i),'pass',len(a),'tagged',a.known.sum(),'high',sum(a.sig>4.),flush=True)
    return a
def run():
    out.mkdir(exist_ok=True)
    d=read()
    b=matches(d)
    v=d.loc[np.unique(b[['i','j']])].copy()
    v.to_csv(out/'exposures.csv.gz',index_label='key')
    b.to_csv(out/'pairs.csv.gz',index=False)
    print(b.groupby(['known',b.sig>4]).span.agg(['size','median']))
if __name__=='__main__':run()
