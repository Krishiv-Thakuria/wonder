"""Rank DECam fields near plausible pre-discovery paths of single-night Rubin groups."""
from reflex_return import *
from north_fields import all_visits
from survey_api import nsc,object_query,write
from survey_match import prepare
from sky import EQ2ECL,lonlat,tdb,C
from season_fifth import predict
from scipy.spatial import cKDTree
where=out/'precovery'
def circular(x):
    u=vec(x.ra,x.dec)
    o=observer(np.array([x.mjd]),'X05')[0]
    r=np.arange(32.,210.,.25)
    z=u*r[:,None]+o
    p=np.cross(EQ2ECL[2],z)
    v=unit(p)*np.sqrt(SYSTEM/norm(z))[:,None]
    apparent=(v@basis(u)[:2].T*AS/24.+[x.refx,x.refy])/r[:,None]
    residual=norm(apparent-[x.vx,x.vy])
    j=residual.argmin()
    return np.r_[z[j],v[j]],tdb(x.mjd)-r[j]/C,residual[j]/x.err
def rank(x,e):
    s,t,c=circular(x)
    near=norm(vec(e.ra,e.dec)-vec(x.ra,x.dec))*AS/3600.
    a=e[(near<22)&(e.depth95>x.mag-.92)&(e.fwhm<1.85)].copy()
    if not len(a):return
    dt=a.mjd.to_numpy()
    pos=predict(s[None,:],tdb(dt)-t,observer(dt,'W84'))[0][0]
    d=norm(pos-vec(a.ra,a.dec))*AS/3600.
    a['target_ra'],a['target_dec']=lonlat(pos)
    a['quality']=np.exp(-.5*(d/2.)**2)*np.clip(a.depth95-x.mag+1.,.07,1.6)
    a['bound']=d
    sky=vec(a.ra,a.dec)
    q=np.unique(np.round(a.loc[a['bound']<2.4,['ra','dec']]*2)/2,axis=0)
    plan=[]
    for (ra,dec),idx in zip(q,cKDTree(sky).query_ball_point(vec(*q.T),.94*3600./AS)):
        y=a.iloc[idx]
        if len(y)<5:continue
        nights=y.mjd.astype(int).nunique()
        if nights<4:continue
        score=np.sqrt(y.quality.sum()*nights)*np.exp(-.4*(norm(vec(ra,dec)-unit(pos.mean(axis=0)))*AS/3600)**2)
        plan.append(dict(i=x.name,ra=ra,dec=dec,score=score,depth=y.depth95.median(),nights=nights,r0=norm(s[:3]),misfit=c))
    if plan:
        p=pd.DataFrame(plan).sort_values('score',ascending=False)
        yield p.iloc[0].to_dict()
        k=norm(vec(p.ra,p.dec)-vec(p.ra.iloc[0],p.dec.iloc[0]))*AS/3600.
        if any(k>1.45):yield p[k>1.45].iloc[0].to_dict()
def schedule():
    a=pd.read_csv(out/'groups.csv',dtype={'name':str})
    e=all_visits()
    z=[]
    for i,x in a.iterrows():
        if i not in (0,1,3,4,5,8,9,11,12,13,14,18,20,22,24,25,26,27):continue
        z.extend(rank(x,e))
    p=pd.DataFrame(z)
    p['i']=p.i.astype(int)
    return p
def path(i):return where/f'pre-{i:02d}.csv.gz'
def ask(i,x):
    q=object_query(x.ra,x.dec,1.20)
    # Explicit strict shape cut at the database to limit each response.
    q+=' and fwhm between 0.40 and 2.80 and bsemi>0.50*asemi'
    raw=nsc(q,timeout=240)
    n=raw.count(b'\n')-1
    if not raw.startswith(b'id,ra,dec,mjd') or not raw.endswith(b'\n') or n in (100000,250000,500000,1000000):raise ValueError(str(raw[:80]))
    write(path(i),raw)
    print('field',i,'rows',n,flush=True)
def run(limit):
    where.mkdir(exist_ok=True)
    t=where/'plan.csv'
    if not t.exists():schedule().to_csv(t,index=False)
    p=pd.read_csv(t)
    print(p.round(3).to_string(index=True),flush=True)
    failed=0
    for i,x in p.iloc[:limit].iterrows():
        if path(i).exists():continue
        if (ROOT/'halt').exists() or (out/'stop').exists() or (where/'stop').exists():return
        if sum(f.stat().st_size for f in where.rglob('*') if f.is_file())>145e6:return
        try:
            print('request',i,x.ra,x.dec,flush=True)
            ask(i,x)
            failed=0
        except (requests.RequestException,ValueError) as exc:
            failed+=1
            print(type(exc).__name__,str(exc)[:125],flush=True)
            if failed>=2 or getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(72+failed*90)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=15)
    run(p.parse_args().limit)
