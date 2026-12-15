"""Resolve averaged measurements and search other seasons at the updated orbit."""
from four_to128 import *
from rubin_dig import requests_for,extract,bands,ROOT,nsc,write
from sky import unit,C,earth
from scipy.interpolate import CubicSpline
import time,hashlib
def plan(h):
    a=all_visits().copy()
    a['mid']=a.mjd+a.exptime/172800.
    t=a.mid.values
    dates=np.arange(int(t.min())-2,int(t.max())+3)
    f=h.g.integrate(h.state,h.epoch,min(dates)-5,max(dates)+3)
    v=f(dates)[:,:3]-earth(dates)
    v=f(dates-norm(v)/C)[:,:3]-earth(dates)
    dist=AS*norm(CubicSpline(dates,unit(v))(t)-vec(a.ra,a.dec))/3600
    b=a[dist<1.22].copy()
    b['dist']=dist[dist<1.22]
    pos,c,_=h.predict(b.mid.values,'W84')
    b['lon'],b['lat']=pos.T
    b['sig'],b['minor']=np.sqrt(np.linalg.eigvalsh(c))[:,::-1].T
    b['c00'],b['c01'],b['c11']=c[:,0,0],c[:,0,1],c[:,1,1]
    b['name']=label
    b['V']=22.44
    b['margin']=b.depth95+b['filter'].map(bands)-b.V
    return b
def retrieve():
    old=pd.read_csv(dest/'TO128-old.csv',dtype={'code':str})
    z=pd.read_csv(dest/'TO128-initial.csv').iloc[0]
    d=pd.read_csv(dest/'TO128-matches.csv').sort_values('mjd')
    b=plan(combine(old,d,z))
    w=ROOT/'TO128'
    w.mkdir(exist_ok=True)
    b.to_csv(w/'plan.csv',index=False)
    b.loc[b.mid.astype(int).isin(d.mjd.astype(int)),'margin']=1.
    q=list(requests_for(b))
    q.sort(key=lambda item:(int(item[1].mid.min()) not in set(d.mjd.astype(int)),-item[1].margin.max()))
    print('visits',len(b),'queries',len(q),flush=True)
    limit=0
    for sql,x in q:
        if (ROOT/'halt').exists() or (w/'stop').exists():return
        p=w/(hashlib.sha256(sql.encode()).hexdigest()[:17]+'.csv.gz')
        new=not p.exists()
        if new:
            print('request',x.mid.min(),len(x),flush=True)
            raw=nsc(sql,timeout=360)
            if not raw.startswith(b'mjd,ra,dec,') or b'ERROR' in raw or raw.count(b'\n')>100000:raise ValueError(raw[:100])
            write(p,raw)
        a=extract(x,pd.read_csv(p))
        if len(a):a=a[a.sep<10.].sort_values('sep')
        else:a=a.assign(sep=np.nan,distance=np.nan,diff=np.nan)
        if len(a):print(a[['expnum','mid','sep','mag_auto','filter','objectid']].round(4).head(7).to_string(index=False),flush=True)
        a.to_csv(p.with_suffix('.matched'),index=False)
        if new:time.sleep(61)
if __name__=='__main__':retrieve()
