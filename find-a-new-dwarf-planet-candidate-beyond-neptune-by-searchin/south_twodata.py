"""Return to original exposure coordinates at both observatories."""
from south_twomotions import *
from decam_colorid import measure
from decam_colortest import timed
from north_fields import all_visits
from sky_drift import sql
from sky_driftfit import measure as exposures

def gather():
    src=[];pts=[]
    for p in sorted(base.glob('*/states.csv.gz')):
        d=pd.read_csv(p).assign(tile=int(p.parent.name))
        src.append(d)
        a=pd.read_csv(p.parent/'input.csv.gz')
        pts.append(a[a.id.isin(' '.join(d.ids).split())])
    a=pd.concat(src,ignore_index=True)
    q=pd.concat(pts,ignore_index=True).drop_duplicates('id').sort_values('id')
    assert len(set(' '.join(a.ids).split()))==len(q)
    return a,q

def fetch(sky=True,camera=True):
    a,q=gather()
    print('trials',len(a),'groups',len(q),'unique',a.ids.nunique(),flush=True)
    b=q[q.code=='Q55']
    d=pd.DataFrame(dict(object_id=b.id.str.slice(2).astype(int)))
    if stop():return
    f=base/'sky.csv'
    if sky:
        if not f.exists():
            groups=[]
            for i in range(0,len(d),78):
                if stop():return
                query=sql(d.iloc[i:i+78])
                fresh=not file(query).exists()
                groups.append(get(query,6300))
                if fresh and i+78<len(d):time.sleep(89)
            pd.concat(groups,ignore_index=True).to_csv(f,index=False)
        z=pd.read_csv(f)
        print('SkyMapper',len(z),'groups',z.object_id.nunique(),flush=True)
    if not camera:return
    u=sorted({k for s in q[q.code=='W84'].id for k in s.split('+')})
    x=pd.DataFrame(dict(id=u,ndet=1))
    print('NSC objects',len(x),flush=True)
    for i in range(0,len(x),185):
        if stop():return
        p=base/f'camera-{i}'
        p.mkdir(exist_ok=True)
        fresh=not (p/'measure.csv.gz').exists()
        r=measure(x.iloc[i:i+185],p)
        if r is None:return
        print('NSC',i,len(r),r.objectid.nunique(),flush=True)
        if fresh and i+185<len(x):time.sleep(113)

def points(q,ex):
    sky=exposures(pd.read_csv(base/'sky.csv'))
    s=sky.assign(id='SM'+sky.object_id.astype(str),code='Q55',sigma=np.hypot(.09,sky.sig),ratio=1.,expnum=sky.image_id)
    z=pd.concat([pd.read_csv(f) for f in sorted(base.glob('camera-*/measure.csv.gz'))],ignore_index=True)
    x=timed(z[z.exposure.isin(ex.exposure)],ex)
    x['ratio']=x.fwhm/ex.set_index('exposure').fwhm.loc[x.exposure].to_numpy()
    m=q[q.code=='W84'][['id','mjd']].copy()
    m['objectid']=m.id.str.split('+',regex=False)
    y=m.explode('objectid').rename(columns={'mjd':'start0'}).merge(x,on='objectid')
    y=y[abs(y.mjd-y.start0)<.37].copy()
    y=y.assign(code='W84',sigma=y.sig)
    n=y.groupby('id').expnum.transform('size')
    b=y[(n>1)&~y.id.isin(y.id[y.duplicated(['id','expnum'],keep=False)])]
    print('DECam',len(b),'groups',b.id.nunique(),'SkyMapper',len(s),s.id.nunique(),flush=True)
    k=['id','expnum','code','mjd','ra','dec','V','sigma','ratio','flags']
    return pd.concat([b[k],s[k]],ignore_index=True)
if __name__=='__main__':fetch()
