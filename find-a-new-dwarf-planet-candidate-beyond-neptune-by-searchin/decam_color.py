"""Find repeat DECam fields with closely timed filters that can measure a moving object's color."""
from north_fields import *
from skymapper import cone,get,file
import requests,time,json,argparse
from collections import Counter
work=ROOT/'chromatic'
def visits():
    x=all_visits()
    x=x[(abs(x.glat)>9)&(abs(x.elat)<52)&(x.nmeas>6000)&(x.fwhm<1.65)&(x.depth95>21.7)].copy().reset_index(drop=True)
    # Sampled pairs are used for coverage ranking alone.
    v=vec(x.ra,x.dec)
    i=np.arange(len(x))
    both=[]
    for shift in range(1,9):
        a=i[:-shift]
        b=i[shift:]
        dt=(x.mjd.values[b]-x.mjd.values[a])*86400.
        ok=(dt>48)&(dt<920)&(x['filter'].values[a]!=x['filter'].values[b])&(AS*norm(v[a]-v[b])<4300)
        both.extend(a[ok])
    d=x.loc[np.unique(both)].copy()
    d['night']=d.mjd.astype(int)
    return d.reset_index(drop=True)
def ranked():
    d=visits()
    y=vec(d.ra,d.dec)
    tree=cKDTree(y)
    # Score by cadence within a 1.6 degree radius for a long-distance target.
    m=d.mjd.to_numpy()
    trial=np.unique(np.round(y*95).astype(int),axis=0,return_index=True)[1]
    rows=[]
    for j in trial:
        ids=tree.query_ball_point(y[j],1.6*3600/AS)
        z=m[ids]
        yr=((z-z.min()+100)//365.25).astype(int)
        n=len(set(yr))
        if n<3:continue
        count=np.bincount(yr)
        u=np.unique(z.astype(int))
        score=(n+.25*sum(count>=4))*np.log1p(len(u))*np.log1p(np.minimum(count,18).sum())
        rows.append(dict(score=score,j=j,years=n,nights=len(u),total=len(ids)))
    a=pd.DataFrame(rows).sort_values('score',ascending=False)
    used=[]
    keep=[]
    for r in a.itertuples():
        if len(used) and np.min(norm(y[used]-y[r.j]))<2.21*3600/AS:continue
        used.append(r.j)
        keep.append(r.Index)
    f=a.loc[keep].join(d[['ra','dec','elat','glat']],on='j')
    return f.reset_index(drop=True)
def plan():
    work.mkdir(exist_ok=True)
    p=work/'plan.csv'
    if not p.exists():ranked().to_csv(p,index=False)
    return pd.read_csv(p)
def sql(r):
    mags=['g','r','i','z','vr']
    cols=','.join(b+k for b in mags for k in ['mag','err'])
    return ('SELECT id,ra,dec,mjd,raerr,decerr,ndet,nphot,deltamjd,flags,fwhm,asemi,bsemi,class_star,'+cols+
       ' FROM ext.nsc_dr2 WHERE '+cone(r.ra,r.dec,.233 if r.total>350 else .47,'ra','dec')+
       ' AND ndet BETWEEN 2 AND 9 AND deltamjd BETWEEN .00051 AND .077 AND flags<=3 AND fwhm BETWEEN .43 AND 2.7 AND bsemi>.54*asemi')
def run(start,last):
    d=plan()
    fails=0
    size=0
    for j,r in d.iloc[start:last].iterrows():
        if (ROOT/'halt').exists() or (work/'stop').exists() or size>85000000:break
        q=sql(r)
        live=not file(q).exists()
        try:
            a=get(q)
            size+=file(q).stat().st_size
            print(j,'rows',len(a),'nights',a.mjd.astype(int).nunique(),'total bytes',size,flush=True)
            fails=0
        except (requests.RequestException,ValueError) as e:
            fails+=1
            print(str(e)[:280],flush=True)
            if fails>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
        if live and j+1<last:time.sleep(91+90*fails)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--start',type=int,default=0)
    a.add_argument('--last',type=int,default=0)
    q=a.parse_args()
    print(plan().shape,flush=True)
    if q.last:run(q.start,q.last)
    else:print(plan().head(18).round(2).to_string())
