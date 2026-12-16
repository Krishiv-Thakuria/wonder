"""Build a sparse bright-alert sample before making any same-night associations."""
from rubin_tap import base,ROOT
from sky import vec,norm,observer,tdb,AS,unit,basis,lonlat,dot,SYSTEM
from astropy.time import Time
from scipy.spatial import cKDTree
import numpy as np,pandas as pd,time,sys,gzip,hashlib
home=ROOT/'singlechain'
def stop():return (ROOT/'halt').exists() or (home/'stop').exists()
def gather():
    home.mkdir(exist_ok=True)
    parts=[]
    tags=[]
    for j,f in enumerate(sorted(base.glob('*.csv.gz'))):
        if stop():return
        try:
            with gzip.open(f,'rt') as stream:
                names=stream.readline().strip().split(',')
            if not {'templateflux','measurement_id','psfflux','band','ra','dec','mjd'}.issubset(names):continue
            a=pd.read_csv(f,low_memory=False)
        except (gzip.BadGzipFile,EOFError,ValueError):continue
        if not len(a):continue
        n=len(a)
        use=(a.isnegative==False)&(a.isdipole==False)&a.mjd.between(60700.,61700.)&a.ra.notna()&a.dec.notna()
        use&=a.band.between(1,6)&(a.psfflux>730.)&(a.psfflux>5.4*a.psffluxerr)
        v=31.4-2.5*np.log10(a.psfflux.clip(lower=1.))+a.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
        islow=(a.templateflux<.68*a.psfflux)|a.templateflux.isna()
        use&=v.between(18.0,23.69)&islow&(a.reliability.fillna(.51)>.32)
        b=a[use].copy()
        if not len(b):continue
        b['V']=v.loc[b.index]
        b['tag']=b.ssobjectid.fillna(0)!=0
        b['sn']=b.psfflux/b.psffluxerr
        b['sig']=np.maximum(b.raerr,b.decerr).fillna(.000027).mul(3600.).clip(.055,.20)
        b['ratio']=b.templateflux/b.psfflux
        k=b[['measurement_id','ra','dec','band','mjd','V','tag','sn','sig','reliability','ratio']].copy()
        parts.append(k)
        tags.append(dict(tag=f.stem,rows=n,selected=len(k)))
        if j%80==0:print(j,sum(r['rows'] for r in tags),sum(map(len,parts)),flush=True)
    d=pd.concat(parts,ignore_index=True)
    assert d.measurement_id.dtype.kind in 'iu'
    a=d.sort_values('tag',ascending=False,kind='stable').drop_duplicates('measurement_id').sort_values('mjd').reset_index(drop=True)
    t,ix=np.unique(a.mjd.to_numpy(),return_inverse=True)
    a['mjd']=Time(t,format='mjd',scale='tai').utc.mjd[ix]
    a['night']=(a.mjd-.6).astype(int)
    print('files',len(tags),'rows',sum(r['rows'] for r in tags),'kept',len(d),'unique',len(a),
              'tag',sum(a.tag),'times',len(t),'nights',a.night.nunique(),flush=True)
    pd.DataFrame(tags).to_csv(home/'files.csv',index=False)
    # Remove sky positions that repeat outside this observing night.
    q=vec(a.ra,a.dec)
    near=cKDTree(q)
    _,idx=near.query(q,k=5,distance_upper_bound=.58/AS)
    nn=np.r_[a.night.to_numpy(),-1000][idx]
    a['repeat']=np.any((nn>0)&(nn!=nn[:,:1]),axis=1)
    print(a.groupby([a.tag,a['repeat']]).V.agg(['size','mean']),flush=True)
    a=a[~a['repeat']].reset_index(drop=True)
    print('groups',a.groupby([np.floor((a.night-60700)/120),a.tag]).size().to_dict(),flush=True)
    if len(a)>1280000:print('dense, reconsider');return
    a.to_csv(home/'positive.csv.gz',index=False)
if __name__=='__main__':gather()
