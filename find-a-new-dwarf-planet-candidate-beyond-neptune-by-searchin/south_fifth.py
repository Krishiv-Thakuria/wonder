"""Retrieve individual SkyMapper exposures, refit, predict unrelated DECam images."""
from south_promising import *
from sky_drift import sql
import requests,time
import hashlib

def resolve_batch(a,b):
    ids=pd.DataFrame({'object_id':sorted({int(s[2:]) for s in ' '.join(a.ids).split() if s.startswith('SM')})})
    if not len(ids):return b
    key=hashlib.sha256(sql(ids).encode()).hexdigest()[:11]
    path=short/('points-'+key+'.csv')
    if not path.exists():
        if stop():return
        raw=get(sql(ids),15000)
        raw.to_csv(path,index=False)
    z=measure(pd.read_csv(path))
    y=z.assign(id='SM'+z.object_id.astype(str),sigma=np.hypot(z.sig,.09),code=site)
    keys=['mjd','ra','dec','V','id','code','sigma']
    print('masters',len(ids),'measured',y.id.nunique(),'exposures',len(y),flush=True)
    return pd.concat([b[b.code!=site][keys],y[keys]],ignore_index=True)

def predictions(r,b,ex,min_groups=4,max_spread=1.38):
    x=b[b.id.isin(r.ids.split())].sort_values('mjd')
    if x.id.nunique()<min_groups:return
    f=Fit(x.mjd,x.code.to_numpy(),x.ra,x.dec,x.sigma,epoch=r.epoch,limits=(55000.,62000.)).solve(r[statecols].to_numpy(float))
    el=elements(f.state)
    c=dict(epoch=f.epoch,**dict(zip(statecols,f.state)),**el,n=len(x),maxerr=max(norm(f.res)),rms=f.rms,
           p=chi2.sf(f.chi2,2*len(x)-6),H=x.V.median()-5*np.log10(el['r']*norm(f.state[:3]-f.obs).mean()),
           spread=np.ptp(x.V.to_numpy()),ids=r.ids)
    if c['p']<.005 or el['q']<15 or el['e']>=1 or c['spread']>max_spread:return c,None
    e=ex[AS*norm(vec(ex.ra,ex.dec)-vec(x.ra.mean(),x.dec.mean()))<19*3600].copy()
    e['mid']=e.mjd+e.exptime/172800.
    dt=np.min(abs(e.mid.to_numpy()[:,None]-x.mjd.to_numpy()),axis=1)
    e=e[dt>.6].copy()
    if not len(e):return c,None
    u,cov,dist=f.predict(e.mid,'W84')
    e['formal']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    e['sep']=AS*norm(vec(e.ra,e.dec)-vec(*u.T))/3600.
    e['pra'],e['pdec']=u.T
    e['night']=(e.mid-.6).astype(int)
    e['limitV']=pd.to_numeric(e.depth95,errors='coerce')+e['filter'].str.lower().map({'g':-.43,'r':.3,'i':.54,'z':.68,'vr':.1})
    e['depth']=e.limitV-x.V.median()
    e['score']=e.depth-.56*e.formal-.4*e.sep-.17*e.fwhm
    t=e[(e.sep<1.082)&(e.formal<6)&(e.depth>-.75)].sort_values('score',ascending=False)
    return c,t.drop_duplicates('night').head(16)[['mid','night','expnum','exptime','filter','depth','score','sep','formal','pra','pdec']]

def run(p,limit=85):
    a,b=tables()
    v=rank(a,b)
    for done in sorted(short.glob('recovery-*/selection.csv')):
        if done.parent!=p:v=v[~v.key.isin(pd.read_csv(done).key)]
    v=v.head(limit).reset_index(drop=True)
    if not len(v):return
    p.mkdir(exist_ok=True)
    v.to_csv(p/'selection.csv',index=False)
    y=resolve_batch(v,b)
    if y is None:return
    y=y[y.id.isin(' '.join(v.ids).split())]
    y.to_csv(p/'seeds.csv',index=False)
    ex=all_visits()
    rows=[];visits=[]
    for j,r in v.iterrows():
        if stop():return
        out=predictions(r,y,ex)
        if out is None:continue
        c,e=out
        if e is not None and len(e):visits.append(e.assign(trial=j))
        rows.append(dict(trial=j,visits=len(e) if e is not None else 0,**c))
    a=pd.DataFrame(rows)
    a.to_csv(p/'refit.csv',index=False)
    print('resolved',len(a),'with coverage',sum(a.visits>0),'nights',a.visits.sum(),flush=True)
    if not len(visits):return
    t=pd.concat(visits,ignore_index=True)
    t.to_csv(p/'plan.csv',index=False)
    print(a[a.visits>0][['trial','n','visits','inc','q','H','p','spread']].round(3).head(12).to_string(index=False))

def compare(t,o):
    q=o[(o.deltamjd<.36)&(o.mjd>55000)&(o.mjd<61000)].copy()
    if not len(q):return pd.DataFrame()
    ii,jj=np.where(abs(q.mjd.to_numpy()[:,None]-t.mid.to_numpy())<.09)
    a=q.iloc[ii].reset_index(drop=True)
    b=t.iloc[jj].reset_index(drop=True)
    a['err']=AS*norm(vec(a.ra,a.dec)-vec(b.pra,b.pdec))
    a['sig']=a.err/np.hypot(b.formal,.3)
    a['expnum']=b.expnum
    a['trial']=b.trial
    return a[a.err<23].sort_values('sig')
def check_all(p):
    t=pd.read_csv(p/'plan.csv')
    out=[]
    for j in range(0,len(t),57):
        if stop():return
        x=t.iloc[j:j+57]
        dest=p/f'unused-{j}.csv.gz'
        fresh=not dest.exists()
        o=retrieve(x.assign(ra=x.pra,dec=x.pdec),dest,.0066)
        a=compare(x,o)
        print(j,'n',len(o),'near',len(a),flush=True)
        if len(a):
            out.append(a)
            q=pd.concat(out,ignore_index=True).sort_values('sig')
            q.to_csv(p/'near.csv',index=False)
            print(a[['trial','id','mjd','expnum','err','sig']].round(4).head(3).to_string(index=False),flush=True)
        if fresh:time.sleep(95)

if __name__=='__main__':
    p=short/'recovery-1'
    if not (p/'plan.csv').exists():run(p)
    if (p/'plan.csv').exists():check_all(p)
