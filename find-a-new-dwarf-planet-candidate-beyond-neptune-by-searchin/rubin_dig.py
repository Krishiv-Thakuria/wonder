"""Search for older counterparts within the uncertainty ellipse of the two-year orbit."""
from rubin_legacy import *
from survey_api import write
import hashlib


def requests_for(x):
    y=x.sort_values('mid')
    y=y[(y.margin>-.65)&(y.fwhm<2.2)&(y.dist<1.15)].copy()
    each=[]
    for k,g in y.groupby(y.mid.astype(int)):
        high=g.nlargest(16,'margin')
        u=vec(high.lon,high.lat)
        o=unit(u.mean(axis=0))
        ra,dec=lonlat(o)
        radius=min(780.,max(65.,np.max(norm(u-o)*AS+4.2*high.sig+7.)))
        term=f'(q3c_radial_query(ra,dec,{ra:.7f},{dec:.7f},{radius/3600.:.7f}) and mjd between {high.mjd.min()-.003:.7f} and {high.mjd.max()+.003:.7f})'
        each.append((term,high))
    for term,high in each:
        sql="""select mjd,ra,dec,raerr,decerr,mag_auto,magerr_auto,flags,asemi,bsemi,fwhm,
        class_star,ccdnum,measid,objectid,exposure,filter from nsc_dr2.meas where """+term
        yield ' '.join(sql.split()),high


def extract(plan,b):
    key=['expnum','mid','lon','lat','sig','minor','c00','c01','c11','margin','V','name','exposure']
    a=b.merge(plan[key],on='exposure',validate='many_to_one')
    if not len(a):return a
    v=vec(a.lon,a.lat)
    xy=AS*np.einsum('nij,nj->ni',basis(v)[:,:2],vec(a.ra,a.dec)-v)
    a['east'],a['north']=xy.T
    a['sep']=norm(xy)
    cov=a[['c00','c01','c01','c11']].values.reshape(-1,2,2)+np.eye(2)*.23**2
    a['distance']=np.sqrt(np.einsum('ni,nij,nj->n',xy,np.linalg.inv(cov),xy))
    a['diff']=a.mag_auto+a['filter'].map(bands)-a.V
    return a


def ordered(d):
    priority=['2025 NB192','2025 NK190','2025 NR189','2025 ND497','field73','2025 LP3','2025 OH343']
    return priority+sorted(set(d.name)-set(priority)-{'field37','field38'})


def run(names=None):
    plan=pd.read_csv(home/'plan.csv')
    error=0
    for label in (names or ordered(plan)):
        q=plan[plan.name==label]
        rows=[]
        failed=False
        for sql,x in requests_for(q):
            if (ROOT/'halt').exists() or (home/'stop').exists():return
            p=home/(hashlib.sha256(sql.encode()).hexdigest()[:17]+'.csv.gz')
            if not p.exists():
                try:
                    print('request',label,len(x),flush=True)
                    raw=nsc(sql,timeout=350)
                    if not raw.startswith(b'mjd,ra,dec,') or b'ERROR' in raw or raw.count(b'\n')>200000:raise ValueError(raw[:100])
                    write(p,raw)
                    error=0
                except Exception as e:
                    error+=1
                    print('error',str(e)[:125],flush=True)
                    if error>=3 or getattr(getattr(e,'response',None),'status_code',0) in [401,403,429]:return
                    failed=True
                    time.sleep(60)
                    continue
                time.sleep(34)
            a=extract(x,pd.read_csv(p))
            if len(a):
                rows.append(a)
                print(label,len(a),'within five',sum(a.distance<5),flush=True)
        if rows:
            t=pd.concat(rows,ignore_index=True)
            sub=t[(t.distance<5)&(abs(t['diff'])<1.4)]
            print('matches',label,len(t),len(sub),'dates',sub.mjd.astype(int).nunique(),'complete',not failed,flush=True)
            print(sub[['expnum','mid','filter','mag_auto','objectid','sep','distance','diff','flags']].sort_values('distance').head(6).round(3).to_string(index=False),flush=True)
            t.to_csv(home/(label.replace(' ','_')+'-screen.csv.gz'),index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('names',nargs='*')
    run(p.parse_args().names)
