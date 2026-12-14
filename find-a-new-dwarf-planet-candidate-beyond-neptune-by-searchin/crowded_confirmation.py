"""An additional night at the fitted position vs eight nearby control positions."""
import argparse,time,hashlib
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from sky import AS,norm,vec,basis
from survey_fields import exposures
from orbit import Fit
from dense_validation import dest,out,ROOT
from bridge_audit import cosmos
from pixels import project

cols=['x','y','z','vx','vy','vz']
offsets=np.array([[0.,0.]]+[[a,b] for a in [-15.,0.,15.] for b in [-15.,0.,15.] if a or b])
filters={'g':-.43,'r':.30,'i':.54,'z':.68,'VR':.1}


def store(src,base,center):
    # Retain detections from the raw single-visit catalog without
    # imposing PSF and centroid cuts used by the linking stages.
    e=exposures().sort_values('mjd').reset_index(drop=True)
    e=e[norm(vec(e.ra,e.dec)-vec(*center))*AS<2.2*3600].copy().reset_index(drop=True)
    e['mid']=e.mjd+e.exptime/172800.
    e['limit']=e.depth95+e['filter'].map(filters)
    schema=np.dtype([('exp','i4'),('x','f4'),('y','f4'),('V','f4'),('id','S23')])
    path=base/'all-visits.bin'
    if not path.exists():
        t=e.mjd.to_numpy()
        with path.with_suffix('.part').open('wb') as f:
            for q in pd.read_csv(src,chunksize=150000,usecols=['mjd','ra','dec','mag','id']):
                x=q.mjd.values
                j=np.searchsorted(t,x)
                k=np.clip(j-1,0,len(e)-1)
                j=np.minimum(j,len(e)-1)
                j=np.where(abs(t[k]-x)<abs(t[j]-x),k,j)
                v=e.iloc[j]
                ok=(abs(t[j]-x)<.000005)&(norm(vec(q.ra,q.dec)-vec(v.ra,v.dec))*AS<1.25*3600)
                a=q[ok]
                if not len(a):continue
                data=np.empty(len(a),dtype=schema)
                data['exp']=j[ok]
                data['id']=a.id.values.astype('S23')
                data['V']=a.mag.values+v['filter'].map(filters).values[ok]
                data['x'],data['y']=project(a[['ra','dec']].values,center).T
                data.tofile(f)
        path.with_suffix('.part').replace(path)
        e[['expnum','mjd']].to_csv(base/'time-index.csv',index=False)
    old=pd.read_csv(base/'time-index.csv')
    assert np.array_equal(e.expnum,old.expnum) and np.max(abs(e.mjd-old.mjd))<1.e-8
    return e,np.memmap(path,dtype=schema,mode='r')


def test(d,r,e,center):
    t=e.mid.to_numpy()
    epoch=float(r.epoch)
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.2,epoch=epoch,
          limits=(min(t),max(t))).solve(np.array([getattr(r,j) for j in cols]))
    # Independent of every position used by the five-point solution.
    ok=np.min(abs(t[:,None]-d.mjd.values),axis=1)>.55
    u=e[ok].copy()
    rd,cov,_=f.predict(t[ok],'W84')
    a=project(rd,center)
    u['x']=a[:,0]
    u['y']=a[:,1]
    u['ra0'],u['dec0']=rd.T
    u['sep']=norm(vec(*rd.T)-vec(u.ra,u.dec))*AS/3600
    u['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    u['dt']=abs(u.mid-epoch)
    u['v']=d.V.median()
    u['margin']=u.limit-u.v
    return u[(norm(a)<.85*3600)&(u.sep<1.07)&(u.sigma<1.5)].copy()


def queue(field):
    if field==28:
        a=pd.read_csv(out/'audited.csv')
        data=pd.read_csv(out/'members.csv').set_index('id')
        for r in a[a.fast==0].itertuples():
            label=hashlib.sha256(r.key.encode()).hexdigest()[:14]
            yield label,r,data.loc[r.ids.split()].sort_values('mjd').reset_index()
    else:
        a=pd.read_csv(cosmos/'audit.csv')
        if 'hold' not in a:return
        for r in a[(a.hold<1)&(a.fast==0)].itertuples():
            yield r.key,r,pd.read_csv(cosmos/(r.key+'.csv'))


def compare(raw,p):
    # Per-exposure indexed positions. Sort the catalog only once per
    # batch, then query small subtrees rather than holding a 5M-row tree.
    j=np.argsort(raw['exp'],kind='stable')
    exp=raw['exp'][j]
    z=[]
    for i,d in p.groupby('ex'):
        lo,hi=np.searchsorted(exp,[i,i+1])
        if lo==hi:continue
        a=raw[j[lo:hi]]
        points=np.column_stack([a['x'],a['y']])
        query=d[['x','y']].values[:,None,:]+offsets
        dist,ix=cKDTree(points).query(query,distance_upper_bound=1.5)
        rows,shift=np.where(dist<1.5)
        if not len(rows):continue
        v=d.iloc[rows].copy()
        match=a[ix[rows,shift]]
        v['sepMatch']=dist[rows,shift]
        v['control']=shift
        v['id']=np.char.decode(match['id'])
        v['V']=match['V']
        z.append(v[abs(v.V-v.v)<1.3])
    return pd.concat(z,ignore_index=True) if z else pd.DataFrame(columns=['path','control','id','sepMatch','V'])


def run(field,minutes):
    work=(out if field==28 else cosmos)/'predictions'
    work.mkdir(parents=True,exist_ok=True)
    src=dest/'0028.csv.gz' if field==28 else ROOT/'fields'/'0056.csv.gz'
    center=(37.,-4.5) if field==28 else (150.5,2.)
    e,raw=store(src,work,center)
    print('catalog',field,len(e),'exposures',len(raw),'positions',flush=True)
    e['ex']=e.index
    end=time.monotonic()+minutes*60
    while True:
        new=[]
        for key,r,d in queue(field):
            if (work/(key+'.csv.gz')).exists():continue
            if (ROOT/'halt').exists():return
            z=test(d,r,e,center)
            z['path']=key
            z['ids']=r.ids
            z['held']=r.hold
            new.append((key,z))
            if len(new)>=150:break
        if new:
            p=pd.concat([q for _,q in new],ignore_index=True)
            hits=compare(raw,p) if len(p) else pd.DataFrame(columns=['path','control','id','sepMatch','V'])
            for key,g in new:
                g=g.merge(hits[hits.path==key][['ex','control','id','sepMatch','V']],on='ex',how='left') if len(hits) else g.assign(control=np.nan,id='',sepMatch=np.nan,V=np.nan)
                g.to_csv(work/(key+'.csv.gz'),index=False)
            print('new',len(new),'predictions',len(p),'center',sum(hits.control==0),
                  'offset',sum(hits.control>0),flush=True)
        if len(new)==150:continue
        if time.monotonic()>=end or (ROOT/'halt').exists():break
        time.sleep(200)
    report(field)


def report(field):
    work=(out if field==28 else cosmos)/'predictions'
    files=list(work.glob('*.csv.gz'))
    if not files:return
    a=pd.concat([pd.read_csv(p) for p in files],ignore_index=True)
    print('paths',len(files),'predictions',len(a.drop_duplicates(['path','expnum'])))
    print(a.groupby('control').size().to_dict())
    b=a[a.control==0].sort_values('sepMatch')
    b.to_csv(work/'matches.csv',index=False)
    print(b[['path','held','expnum','ex','id','sigma','sepMatch','dt','V','v']].head(12).round(3).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--field',type=int,default=28,choices=[28,56])
    p.add_argument('--minutes',type=int,default=0)
    p.add_argument('--summary',action='store_true')
    a=p.parse_args()
    if a.summary:report(a.field)
    else:run(a.field,a.minutes)
