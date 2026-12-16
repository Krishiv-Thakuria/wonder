"""Profile each two-night candidate and look for constraints from unused exposures."""
from decam_angularsolve import *
from canfind_span import dates,prior
from season_fifth import predict
from sky import tdb
def solution(w,ids,ex):
    parts=[pd.read_csv(f) for f in [w/'measure.csv.gz',w/'pairs'/'measure.csv.gz'] if f.exists()]
    x=pd.concat(parts).drop_duplicates('measid')
    y=timed(x[x.objectid.isin(ids)],ex)
    assert set(y.objectid)==set(ids) and y.expnum.is_unique
    f=profile(y,nr=470,nv=25)
    s=f[f.delta<9]
    print('motion',len(y),'span',np.ptp(y.mjd.to_numpy()),'admissible',len(s),'H',np.round([s.H.min(),s.H.max()],3),flush=True)
    return y,s
def local(y,s,ex,days=75):
    a=ex[(abs(ex.mjd-y.mjd.mean())<days)&~ex.expnum.isin(y.expnum)&(AS*norm(vec(ex.ra,ex.dec)-vec(y.ra.mean(),y.dec.mean()))<4*3600)].copy()
    a['mid']=a.mjd+a.exptime/172800.
    t=a.mid.to_numpy()
    u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0]
    sep=AS*norm(u-vec(a.ra,a.dec))
    mid=unit(u.mean(axis=0))
    a['pra'],a['pdec']=lonlat(mid)
    a['radius']=AS*norm(u-mid).max(axis=0)+3.
    a['frac']=(sep<3670).mean(axis=0)
    a['night']=(a.mid-.6).astype(int)
    a['Vlim']=a.depth95+a['filter'].str.lower().map(correction)
    a=a[(a.frac>0)&(a.Vlim>y.V.median()-1.5)].sort_values('mid')
    print('visits',len(a),'nights',a.night.nunique())
    print(a.groupby('night').agg({'expnum':'count','Vlim':'max','radius':'max','frac':'max'}).head(20).round(3).to_string(),flush=True)
    return a
def prepare():
    w=work/'1000'
    ex=all_visits()
    y,s=solution(w,['104950_14875','104950_15180'],ex)
    p=w/'pairs'
    y.to_csv(p/'motion.csv',index=False)
    s.to_csv(p/'family.csv',index=False)
    a=local(y,s,ex)
    a.to_csv(p/'plan.csv',index=False)
    dates(s,ex).to_csv(p/'visits.csv',index=False)
    prior(s).to_csv(p/'itf.csv',index=False)
if __name__=='__main__':prepare()
