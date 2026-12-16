"""Independently predict DECam nights in the years between a CANFind visit and a discovery arc."""
from canfind_extend import *
from canfind_extra import search
from contextlib import redirect_stdout
import io
ids=[216417,21783,365680,403831,55600]
def predict_more(w,ex):
    b=pd.read_csv(w/'arc.csv',dtype={'code':str})
    with redirect_stdout(io.StringIO()):old,g,x=compare(w)
    if not negative(g.state[None])[0] or x.post.max()>1.1:return pd.DataFrame()
    # Recompute nominal path on a daily grid for a fast footprint check.
    from scipy.interpolate import CubicSpline
    start,end=ex.mjd.min()-2,ex.mjd.max()+3
    g.g=Fit([start,end],'W84',[0.,0.],[0.,0.],.2,epoch=g.epoch).g
    t=np.arange(start,end+1)
    v=g.predict(t,'W84')[0]
    at=CubicSpline(t,vec(*v.T))
    u=at(ex.mjd.to_numpy())
    y=ex[AS*norm(u-vec(ex.ra,ex.dec))<4370].copy()
    if not len(y):return y
    y['mid']=y.mjd+y.exptime/172800.
    y['night']=(y.mid-.6).astype(int)
    y=y[~y.night.isin((np.r_[b.mjd,x.mjd]-.6).astype(int))].copy()
    if not len(y):return y
    pos,c,_=g.predict(y.mid.to_numpy(),'W84')
    y['pra'],y['pdec']=pos.T
    y['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    y['radius']=np.minimum(y.sigma*3.,105.)
    y['sep']=AS*norm(vec(y.ra,y.dec)-vec(*pos.T))/3600.
    y['lim']=y.depth95+y['filter'].str.lower().map({'g':-.43,'r':.30,'i':.54,'z':.68,'vr':.10})
    y['gap']=abs(y.mid-x.mjd.mean())
    y['score']=y.lim-y.sep*.42-.017*y.sigma-y.fwhm*.24+np.minimum(y.gap/450.,1.)*.4
    y=y[(y.sep<1.059)&(y.sigma<210.)&(y.lim>x.V.median()-1.62)]
    return y.sort_values(['score','expnum'],ascending=False)
def assess(y,a):
    rows=[]
    for r in a.itertuples():
        x=y[abs(y.mjd-r.mjd)<.002+.67*r.deltamjd]
        if not len(x):continue
        sep=AS*norm(vec(x.pra,x.pdec)-vec(r.ra,r.dec))
        if min(sep)>3.8+max(x.radius):continue
        h=x.iloc[sep.argmin()]
        rows.append(dict(id=r.id,ndet=r.ndet,night=h.night,dt=h.gap,sep=min(sep),sigma=h.sigma))
    return pd.DataFrame(rows)
def live():
    ex=all_visits()
    for k in ids:
        w=folder/'identify'/str(k)
        if not (w/'new.csv').exists():continue
        p=w/'forecast'
        p.mkdir(exist_ok=True)
        if (p/'measure.csv.gz').exists() or (p/'none').exists():continue
        y=predict_more(w,ex)
        if not len(y):print('no coverage',k,flush=True);continue
        n=y.night.drop_duplicates().head(22)
        y=y[y.night.isin(n)].groupby('night',sort=False).head(4)
        print(k,len(n),'visits',len(y),'gaps',np.round([y.gap.min(),y.gap.max()],2),'sigmas',np.round([y.sigma.min(),y.sigma.max()],3),flush=True)
        y.to_csv(p/'plan.csv',index=False)
        terms=[]
        for j in range(0,len(y),18):
            if (ROOT/'halt').exists() or (folder/'stop').exists():return
            d=y.iloc[j:j+18]
            f=p/f'objects-{j}.csv.gz'
            if not f.exists():
                raw=nsc(search(d),timeout=191)
                if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=8000:raise ValueError(raw[:100])
                write(f,raw)
                time.sleep(60)
            terms.append(pd.read_csv(f))
        a=pd.concat(terms).drop_duplicates('id')
        x=assess(y,a)
        if not len(x):
            (p/'none').touch()
            continue
        print(x.nsmallest(8,'sep').round(3).to_string(index=False),flush=True)
        if len(x)>144:x=x.nsmallest(144,'sep')
        if x.ndet.sum()>2500:continue
        d=measure(x,p)
        if d is None:return
        time.sleep(80)
if __name__=='__main__':live()
