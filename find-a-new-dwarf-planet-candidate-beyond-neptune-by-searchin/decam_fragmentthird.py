"""Seek independent DECam exposures for two 2015 and 2017 associations."""
from decam_fragmentseasons import *
from canfind_forecast import search,assess
from scipy.interpolate import CubicSpline
def plan(f,z,ex):
    t=ex.mjd.to_numpy()+ex.exptime.to_numpy()/172800.
    tt=np.arange(t.min()-2,t.max()+4.)
    rd=f.predict(tt,'W84')[0]
    d=ex[AS*norm(CubicSpline(tt,vec(*rd.T))(t)-vec(ex.ra,ex.dec))<4200].copy()
    d['mid']=d.mjd+d.exptime/172800.
    d['night']=(d.mid-.6).astype(int)
    d=d[~d.night.isin((z.mjd-.6).astype(int))].copy()
    rd,cov,_=f.predict(d.mid.to_numpy(),'W84')
    d['pra'],d['pdec']=rd.T
    d['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    d['radius']=np.minimum(90.,3.5*d.sigma)
    d['gap']=abs(d.mid-z.mjd.mean())
    d['off']=AS*norm(vec(*rd.T)-vec(d.ra,d.dec))/3600.
    d['limitV']=d.depth95+d['filter'].str.lower().map({'g':-.43,'r':.30,'i':.54,'z':.68,'vr':.10})
    d=d[(d.off<1.08)&(d.limitV>z.V.median()-1.55)&(d.sigma<155)].copy()
    print('exposures',len(d),'nights',d.night.nunique(),flush=True)
    if len(d):print(d.groupby('night').agg({'expnum':'size','sigma':'median','limitV':'max','off':'min'}).round(3).to_string(),flush=True)
    return d.sort_values('limitV',ascending=False).groupby('night').head(5)
def fetch(p,d):
    p.mkdir(exist_ok=True)
    d.to_csv(p/'plan.csv',index=False)
    blocks=[]
    for j in range(0,len(d),20):
        raw=p/f'block-{j}.csv.gz'
        if not raw.exists():
            if (ROOT/'halt').exists() or (store/'stop').exists():raise SystemExit
            r=nsc(search(d.iloc[j:j+20]),timeout=214)
            if not r.startswith(b'id,ra,dec') or r.count(b'\n')>=8000:raise ValueError(r[:104])
            write(raw,r)
            time.sleep(103)
        blocks.append(pd.read_csv(raw))
    q=assess(d,pd.concat(blocks).drop_duplicates('id'))
    if not len(q):print('no objects');return
    a=q.sort_values('sep').head(145)
    print(a.head(7).round(3).to_string(index=False),flush=True)
    if (ROOT/'halt').exists() or (store/'stop').exists():return
    if a.ndet.sum()<2400:measure(a,p)
def check(f,p,ex):
    y=pd.read_csv(p/'measure.csv.gz')
    y=timed(y[y.exposure.isin(ex.exposure)],ex).assign(code='W84')
    y['err'],y['sigp']=residual(f,y)
    y['ratio']=y.err/np.hypot(.24,y.sigp)
    print(y.nsmallest(12,'ratio')[['expnum','mjd','V','err','sigp','ratio','flags']].round(4).to_string(index=False))
    return y
def run():
    ex=all_visits()
    for k,name in cases[::-1]:
        p=store/'13'/f'track-{k}'/'long'
        f,z=fit(*series(p,name))
        if k==0:
            b=pd.read_csv(p/'arc.csv',dtype={'code':str})
            f=compare(f,z,b)
            z=pd.concat([z,b],ignore_index=True)
        d=plan(f,z,ex)
        if not len(d):continue
        w=p/'predictions'
        fetch(w,d)
        if (w/'measure.csv.gz').exists():check(f,w,ex)
        time.sleep(107)
if __name__=='__main__':run()
