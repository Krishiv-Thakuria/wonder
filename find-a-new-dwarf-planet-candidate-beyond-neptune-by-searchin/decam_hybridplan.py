"""Find observation windows connecting DECam rates and short-lived isolated positions."""
from decam_hybrid import *
from survey_api import object_query
from pathlib import Path
from sky import tdb
adaptive=workspace/'seasonal'

def plan():
    adaptive.mkdir(exist_ok=True)
    anchors=pd.read_csv(workspace/'anchors.csv.gz')
    a=anchors[(anchors.sig>2.43)&(anchors.bright<2.4)&(anchors.V<24.1)&(anchors.span>.22)].reset_index(drop=True)
    ex=all_visits()
    ex=ex[(ex.fwhm<2.21)&(ex.depth95>20.7)&(ex.exptime>=26.)].reset_index(drop=True)
    te=ex.mjd.to_numpy()
    E=vec(ex.ra,ex.dec)
    t=a.mjd.to_numpy()
    u=vec(a.ra,a.dec)
    f=cKDTree(np.c_[E,te*.00024])
    k=f.query_ball_point(np.c_[u,t*.00024],r=.064)
    visits=[]
    for j,ix in enumerate(k):
        if len(ix)<3:continue
        ii=np.asarray(ix)
        dt=te[ii]-t[j]
        x=(abs(dt)>.6)&(abs(dt)<128.)&(AS*norm(E[ii]-u[j])<7460.)
        idx=ii[x]
        if len(idx)<2:continue
        h=ex.iloc[idx]
        z=h.depth95.to_numpy()>a.V.iat[j]-1.05
        nights=np.unique((te[idx][z]-.6).astype(int))
        if len(nights)<2:continue
        length=np.ptp(np.r_[nights,t[j]])
        if length<9:continue
        visits.append(dict(index=j,count=len(nights),before=sum(nights<t[j]),after=sum(nights>t[j]),span_days=length,depth=h.depth95.median()))
    x=a.join(pd.DataFrame(visits).set_index('index'),how='inner')
    good=x[(x.bright<1.95)&(x.scatter.fillna(0)<.48)].copy()
    q=(.42*good.sig.clip(upper=7.)+.48*np.log1p(good.ndet)+.42*np.log1p(good.span)-.66*good.bright)
    good['merit']=q+.74*np.log1p(good['count'].clip(upper=35))+.33*np.log1p(good.span_days)-.2*good.spread
    good['merit']+=.36*((good.before>0)&(good.after>0))+.4*(good['flags']==0)+.15*good.depth
    good=good.sort_values('merit',ascending=False)
    print('anchors',len(a),'some dates',len(x),'selected',len(good),flush=True)
    index=cKDTree(np.c_[vec(good.ra,good.dec),good.mjd.to_numpy()*.0002])
    covered=set()
    rows=[]
    for j,r in enumerate(good.itertuples()):
        if j in covered:continue
        cells=index.query_ball_point(np.r_[vec(r.ra,r.dec),r.mjd*.0002],.019)
        others=good.iloc[cells]
        covered.update(cells)
        score=r.merit+.31*np.log1p(len(cells))+.55*np.log1p(sum(others.sig>4))-.32*min(3.,abs(r.dec)/30)
        radius=1.08 if r.count<26 else .84
        rows.append(dict(ra=r.ra,dec=r.dec,mjd=r.mjd,radius=radius,n=r.count,anchor=r.id,field=r.field,merit=score,members=len(cells),V=r.V,sig=r.sig))
    d=pd.DataFrame(rows).sort_values('merit',ascending=False).reset_index(drop=True)
    d.index.name='slot'
    d.to_csv(adaptive/'plan.csv')
    print('slots',len(d),flush=True)
    print(d.head(10).round(3).to_string())
    return d

def sql(r):
    q=object_query(r.ra,r.dec,r.radius)
    return q.replace('and ndet=1',f'and mjd between {r.mjd-130.:.4f} and {r.mjd+130.:.4f} and ndet=1')+' limit 125000'
def live(minutes=152,maxbytes=184000000):
    p=adaptive/'plan.csv'
    if not p.exists():plan()
    d=pd.read_csv(p)
    end=time.monotonic()+minutes*60
    fail=0
    for r in d.itertuples():
        if (ROOT/'halt').exists() or (adaptive/'stop').exists() or time.monotonic()>end:return
        f=adaptive/f'{r.slot:04d}.csv.gz'
        if f.exists():continue
        if sum(y.stat().st_size for y in adaptive.glob('*.csv.gz'))>maxbytes:return
        print('slot',r.slot,r.field,r.anchor,r.n,r.members,flush=True)
        try:
            b=nsc(sql(r),timeout=196)
            if not b.startswith(b'id,ra,dec') or b.count(b'\n')>=125000:raise ValueError(b[:75])
            write(f,b)
            print('returned',b.count(b'\n')-1,f.stat().st_size,flush=True)
            fail=0
        except (ValueError,requests.RequestException) as e:
            print(type(e).__name__,str(e)[:72],flush=True)
            if getattr(getattr(e,'response',None),'status_code',None) in (401,403,429):return
            fail+=1
            if fail>=3:return
        time.sleep(101+90*fail)

if __name__=='__main__':live()
