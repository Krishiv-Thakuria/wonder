"""Check for stationary neighbors and unassigned same-night positions around slow trails."""
from decam_fragmentlink import *
from decam_colorblind import retrieve
def near(w,keys,ex):
    p=w/'slow'
    p.mkdir(exist_ok=True)
    a=pd.read_csv(w/'rates.csv')
    a=a[a.k.isin(keys)].copy()
    x=retrieve(a,p/'objects.csv.gz',.0034)
    ids=[]
    for r in a.itertuples():
        z=x.assign(gap=AS*norm(vec(x.ra,x.dec)-vec(r.ra,r.dec)))
        b=z[z.gap<10].sort_values('gap')
        print(r.k,'neighbors',len(b),'anchored',sum(b.id.isin(r.ids.split())),flush=True)
        print(b[['id','mjd','deltamjd','ndet','flags','gap']].round(5).head(9).to_string(index=False),flush=True)
        ids.extend(b.id)
    target=x[x.id.isin(ids)]
    print('sources',len(target),'estimated detections',target.ndet.sum(),flush=True)
    if len(target)>142 or target.ndet.sum()>5200:raise ValueError('large packet')
    if not (p/'measure.csv.gz').exists():time.sleep(75)
    if (ROOT/'halt').exists() or (store/'stop').exists():return
    m=measure(target,p)
    if m is None:return
    d=timed(m[m.exposure.isin(ex.exposure)],ex)
    for r in a.itertuples():
        v=vec(r.ra,r.dec)
        y=d[AS*norm(vec(d.ra,d.dec)-v)<10].copy()
        xy=AS*(vec(y.ra,y.dec)-v)@basis(v)[:2].T
        y['dx'],y['dy']=xy.T
        y['hours']=24*(y.mjd-r.mjd)
        y['gap']=norm(xy-y.hours.to_numpy()[:,None]*[r.vx,r.vy])
        y['base']=y.objectid.isin(r.ids.split())
        y['width']=y.fwhm/ex.set_index('exposure').loc[y.exposure,'fwhm'].to_numpy()
        h=y[(abs(y.hours)<9)&~y.base]
        print(r.k,'extra detections',len(h),'within .6 arcsec',sum(h.gap<.6),'other epochs',sum(abs(y.hours)>=9),flush=True)
        print(h.nsmallest(5,'gap')[['objectid','expnum','V','width','dx','dy','hours','gap']].round(4).to_string(index=False),flush=True)
        y.to_csv(p/f'sources-{r.k}.csv',index=False)
if __name__=='__main__':
    near(store/'9',[33,36],all_visits())
