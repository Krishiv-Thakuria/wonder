"""Recover every SkyMapper exposure of the middle-season residual sample and forecast DECam dates."""
from sky_middlemodels import replay,dest,folder
from sky_drift import get,sql,stop
from sky_driftfit import measure
from south_fifth import predictions,check_all,all_visits,pd,np
def prep(w,faint=False):
    r,b=replay()
    v=b[b.coincidence==0]
    ids=' '.join(v.ids).split()
    z=pd.read_csv(dest/'associations.csv.gz')
    y=z[z.oid.isin(ids)].copy()
    y=y.assign(code='I41',id=y.oid,sigma=.26,V=y.magpsf+y.fid.map({1:-.43,2:.32,3:.55}))
    u=pd.DataFrame({'object_id':sorted({int(s[2:]) for s in ids if s.startswith('SM')})})
    f=w/'raw.csv'
    if not f.exists():
        if stop():return
        raw=get(sql(u),12000)
        raw.to_csv(f,index=False)
    raw=pd.read_csv(f)
    a=measure(raw)
    if faint:
        # Recover only the groups lost to a large magnitude error. Preserve
        # their actual error when computing the astrometric weight.
        extra=raw[(~raw.object_id.isin(a.object_id)) & raw.e_mag_psf.between(.32,.57)].copy()
        bad=measure(extra.assign(e_mag_psf=.32))
        bad["sig"]=np.hypot(.095,.77*extra.set_index("object_id").e_mag_psf.loc[bad.object_id].to_numpy())
        a=pd.concat([a,bad],ignore_index=True)
    z=a.assign(code='Q55',id='SM'+a.object_id.astype(str),sigma=np.hypot(a.sig,.09))
    cols=['id','mjd','code','ra','dec','sigma','V']
    q=pd.concat([z[cols],y[cols]],ignore_index=True)
    print('positions',len(q),'SkyMapper',len(z),'groups',z.id.nunique(),flush=True)
    s=pd.read_csv(dest/'fits.csv.gz')
    v=s.merge(v[['tile','row']],on=['tile','row'])
    if faint:
        used=pd.read_csv(w.parent/"unused"/"refit.csv")
        v=v[~v.row.isin(used.trial)]
    return q,v
def run(w,faint=False,ex=None):
    q,v=prep(w,faint)
    if ex is None:ex=all_visits()
    q.to_csv(w/'seeds.csv',index=False)
    rows=[];forecasts=[]
    for _,r in v.iterrows():
        if stop():return
        out=predictions(r,q,ex)
        if out is None:continue
        c,d=out
        rows.append(dict(trial=r.row,visits=len(d) if d is not None else 0,**c))
        if d is not None and len(d):forecasts.append(d.assign(trial=r.row))
    a=pd.DataFrame(rows)
    a.to_csv(w/'refit.csv',index=False)
    print('individual fits',len(a),'p over .005',sum(a.p>.005),'with coverage',sum(a.visits>0),'predictions',a.visits.sum(),flush=True)
    print(a[a.visits>0][['trial','visits','H','r','q','inc','p','spread']].round(4).head(6).to_string(index=False))
    if forecasts:pd.concat(forecasts,ignore_index=True).to_csv(w/'plan.csv',index=False)
if __name__=='__main__':
    w=folder/'unused'
    w.mkdir(exist_ok=True)
    if not (w/'refit.csv').exists():run(w)
    if (w/'plan.csv').exists():check_all(w)
