"""Fit the two-season association and predict observations from all other years."""
from canfind_second import *
from canfind_extra import search
from known import intersections
from canfind_forecast import assess
def combine(w,ex,show=True):
    x=pd.read_csv(w/'motion.csv')
    u=timed(pd.read_csv(w/'second'/'measure.csv.gz'),ex)
    d=pd.concat([x,u],ignore_index=True).sort_values('mjd').reset_index(drop=True)
    assert d.measid.is_unique and d.expnum.is_unique
    z=pd.read_csv(w/'links.csv').set_index('id').loc['105975_17711']
    ep=tdb(x.mjd.to_numpy()).mean()
    state=z[statecols].to_numpy(float)
    def solve(y):
        return Fit(y.mjd,'W84',y.ra,y.dec,y.sig,epoch=ep,limits=(48000.,62000.)).solve(state)
    y=d[d.mjd<57000]
    a=d[d.objectid=='105975_17711']
    g=solve(pd.concat([y,a]))
    rd,cov,_=g.predict(d.mjd.to_numpy(),'W84')
    d['held']=AS*norm(vec(*rd.T)-vec(d.ra,d.dec))
    d['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    f=solve(d)
    d['err']=norm(f.res)
    print('joint',len(d),'RMS',f.rms,'max',max(d.err),'chi',f.chi2,'max other-night miss',max(d.held.iloc[len(x):]),flush=True)
    print('elements',elements(f.state),flush=True)
    if show:print(d[['objectid','expnum','mjd','V','filter','sig','held','sigma','err']].round(4).to_string(index=False),flush=True)
    return f,d
def forecasts(f,d,ex):
    from scipy.interpolate import CubicSpline
    t=np.arange(ex.mjd.min()-3,ex.mjd.max()+4)
    u=vec(*f.predict(t,'W84')[0].T)
    v=CubicSpline(t,u)(ex.mjd.to_numpy())
    a=ex[AS*norm(v-vec(ex.ra,ex.dec))<3900].copy()
    a['mid']=a.mjd+a.exptime/172800.
    a['night']=(a.mid-.6).astype(int)
    a=a[~a.night.isin((d.mjd-.6).astype(int))]
    rd,cov,_=f.predict(a.mid.to_numpy(),'W84')
    a['pra'],a['pdec']=rd.T
    a['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    a['radius']=a.sigma*4
    a['gap']=np.min(abs(a.mid.to_numpy()[:,None]-d.mjd.to_numpy()),axis=1)
    a['sep']=AS*norm(vec(*rd.T)-vec(a.ra,a.dec))/3600.
    a['lim']=a.depth95+a['filter'].str.lower().map(color)
    a['score']=a.lim-.46*a.sep-.15*a.fwhm
    return a[a.sep<1.055].sort_values('score',ascending=False)
def live():
    ex=all_visits()
    f,d=combine(base,ex)
    if f.rms>.37:return
    p=base/'third'
    p.mkdir(exist_ok=True)
    d.to_csv(p/'arc.csv',index=False)
    y=forecasts(f,d,ex)
    print('forecasts',len(y),y.night.nunique(),y.groupby('night')[['lim','sigma','gap']].max().round(2).to_string(),flush=True)
    y.to_csv(p/'plan.csv',index=False)
    if not (p/'itf.csv').exists():
        h=intersections(f.state,f.epoch)
        print(h.nsmallest(12,'sep').to_string(index=False))
        h.to_csv(p/'itf.csv',index=False)
    if not len(y):return
    a=[]
    for k in range(0,len(y),20):
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        path=p/f'objects-{k}.csv.gz'
        if not path.exists():
            raw=nsc(search(y.iloc[k:k+20]),timeout=189)
            if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=8000:raise ValueError(raw[:100])
            write(path,raw)
            print(k,raw.count(b'\n')-1,flush=True)
            time.sleep(63)
        a.append(pd.read_csv(path))
    if not any(len(i) for i in a):return
    t=assess(y,pd.concat([i for i in a if len(i)]).drop_duplicates('id'))
    if not len(t):return
    print(t.nsmallest(20,'sep').round(3).to_string(index=False),flush=True)
    if len(t)<=154:measure(t,p)
if __name__=='__main__':live()
