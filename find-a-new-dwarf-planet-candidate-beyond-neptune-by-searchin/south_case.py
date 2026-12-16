"""Investigate the five nights in DECam field 16 and the two leads in field 78."""
from south_crossreview import *
from decam_colorblind import retrieve
from sky_drift import sql
from sky_driftfit import measure

def data(w,j):
    a=pd.read_csv(w/'gravity.csv.gz').set_index('row').loc[j]
    v=pd.read_csv(w/'seeds.csv.gz').set_index('id').loc[a.ids.split()].reset_index()
    b=pd.read_csv(w/'hits.csv')
    h=b[(b.control==0)&(b.row==j)]
    x=pd.concat([v,h],ignore_index=True)
    return a,x
def resolve(w,j):
    r,x=data(w,j)
    path=w/f'case-{j}'
    path.mkdir(exist_ok=True)
    q=x[x.code==site]
    if not stop() and len(q):
        ids=pd.DataFrame({'object_id':q.id.str.slice(2).astype(int).unique()})
        z=get(sql(ids),500)
        z.to_csv(path/'raw.csv',index=False)
        b=measure(z)
        print('measurements',b.round(6).to_string(index=False))
        if set(ids.object_id)==set(b.object_id):
            y=b.assign(sigma=np.hypot(b.sig,.09),id='SM'+b.object_id.astype(str),code=site)
            x=pd.concat([x[x.code!=site],y],ignore_index=True)
    x=x.sort_values('mjd').reset_index(drop=True)
    x[['id','mjd','code','ra','dec','V','sigma']].to_csv(path/'positions.csv',index=False)
    return x

def analyze(w,j):
    r,v=data(w,j)
    p=w/f'case-{j}'
    p.mkdir(exist_ok=True)
    d=p/'positions.csv'
    x=pd.read_csv(d) if d.exists() else v.sort_values('mjd').reset_index(drop=True)
    rows=[]
    f=None
    for omit in ['none']+list(x.id.unique()):
        b=x[x.id!=omit];t=x[x.id==omit]
        g=Fit(b.mjd,b.code.to_numpy(),b.ra,b.dec,b.sigma,epoch=r.epoch,limits=(54500.,62000.)).solve(r[statecols].to_numpy(float))
        e=elements(g.state)
        row=dict(omit=omit,n=len(b),rms=g.rms,p=chi2.sf(g.chi2,2*len(b)-6),chi=g.chi2,
                 maxerr=max(norm(g.res)),H=b.V.median()-5*np.log10(e['r']*norm(g.state[:3]-g.obs).mean()),
                 **e,**dict(zip(statecols,g.state)),epoch=g.epoch)
        if len(t):
            u,c,_=g.predict(t.mjd,t.code.to_numpy())
            row['miss']=max(AS*norm(vec(*u.T)-vec(t.ra,t.dec)))
            row['formal']=np.sqrt(np.max(np.linalg.eigvalsh(c)))
        else:f=g
        rows.append(row)
    a=pd.DataFrame(rows)
    a.to_csv(p/'solutions.csv',index=False)
    print(a[['omit','rms','p','maxerr','q','H','r','inc','miss','formal']].round(4).to_string(index=False),flush=True)
    ex=all_visits()
    c=x.iloc[0]
    ex=ex[AS*norm(vec(ex.ra,ex.dec)-vec(c.ra,c.dec))<16*3600].copy()
    ex['mid']=ex.mjd+ex.exptime/172800.
    ex['night']=(ex.mid-.6).astype(int)
    pred,cov,dist=f.predict(ex.mid,'W84')
    ex['pra'],ex['pdec']=pred.T
    ex['formal']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    ex['sep']=AS*norm(vec(ex.ra,ex.dec)-vec(*pred.T))/3600.
    ex['held']=np.min(abs(ex.mid.to_numpy()[:,None]-x.mjd.to_numpy()),axis=1)>.5
    ex=ex[ex.sep<1.09]
    ex['score']=ex.depth95-.38*ex.sep-.18*ex.formal-.25*ex.fwhm
    ex=ex.sort_values('score',ascending=False)
    ex.to_csv(p/'visits.csv',index=False)
    print('visits',len(ex),'other nights',ex[ex.held].night.nunique(),flush=True)
    print(ex[['expnum','mid','filter','depth95','sep','formal','held']].head(10).round(4).to_string(index=False),flush=True)
    return ex,f
def objects(w,j):
    plan,f=analyze(w,j)
    p=w/f'case-{j}'
    a=plan[plan.held&(plan.formal<6.)].drop_duplicates('night').head(25)
    if stop() or not len(a):return
    d=retrieve(a.assign(ra=a.pra,dec=a.pdec),p/'unused.csv.gz',.009)
    print('NSC objects',len(d))
    if len(d):
        y=d[(d.deltamjd<.4)&(d.mjd>55000)&(d.mjd<60400)].copy()
        if len(y):
            u,c,_=f.predict(y.mjd+50/86400.,'W84')
            y['miss']=AS*norm(vec(*u.T)-vec(y.ra,y.dec))
            y['formal']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
            print(y.nsmallest(7,'miss')[['id','mjd','rmag','gmag','miss','formal']].round(5).to_string(index=False),flush=True)
if __name__=='__main__':
    w=area/'edges-clean'/'16'
    resolve(w,55)
    objects(w,55)

def horizons_test(w=area/'edges-clean'/'16'/'case-55'):
    import sky_drifthorizons as jpl
    x=pd.read_csv(w/'positions.csv')
    z=x[x.id=='110621_16248'].assign(object_id='110621_16248')
    jpl.site='W84'
    q=jpl.one(z,'2019 SP191',w)
    q.to_csv(w/'SP191.csv',index=False)
