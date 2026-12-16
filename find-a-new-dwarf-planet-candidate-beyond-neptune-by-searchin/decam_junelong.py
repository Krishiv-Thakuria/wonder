"""Link the May–June 2015 path to isolated tracklets and later Rubin alerts."""
from decam_junesearch import *
from season_fifth import refine,negative
from rubin_tap import base
from astropy.time import Time
import time
home=p/'rubin'
def alerts():
    parts=[]
    for q in sorted(home.glob('*.txt')):
        w=base/(q.stem+'.csv.gz')
        a=pd.read_csv(w,low_memory=False)
        if not len(a):continue
        a=a[(a.isnegative==False)&(a.isdipole==False)&(a.psfflux>0)].copy()
        parts.append(a)
    if not parts:return
    x=pd.concat(parts,ignore_index=True).drop_duplicates('measurement_id').reset_index(drop=True)
    x['mjd']=Time(x.mjd.to_numpy(),scale='tai',format='mjd').utc.mjd
    x['V']=31.4-2.5*np.log10(x.psfflux)+x.band.map({1:-.45,2:.32,3:.58,4:.72,5:.75,6:-1.1})
    x['sig']=np.clip(np.maximum(x.raerr,x.decerr).fillna(.000024)*3600.+.038,.078,.22)
    x['code']='X05'
    x['id']='R'+x.measurement_id.astype(str)
    return x
def tracklets():
    a=pd.read_csv(p/'itf.csv',dtype={'name':str,'code':str})
    z=a[abs(a.mjd-57180.)>120].copy()
    z['V']=z.mag
    z['id']=z.name.str.strip()
    z['sig']=np.where(z.code.isin(['X05','W84','F51','F52']),.18,.35)
    return z

def search(x,s,d):
    obs=observer(x.mjd.to_numpy(),'W84')
    truth=vec(x.ra,x.dec)
    epoch=s.epoch.iat[0]
    tt=tdb(x.mjd.to_numpy())-epoch
    times,idx=np.unique(d.mjd.to_numpy(),return_inverse=True)
    # The same UTC instant may occur at two sites.
    obs2=observer(d.mjd.to_numpy(),d.code.to_numpy('S3'))
    data=vec(d.ra,d.dec)
    pts=s[statecols].to_numpy()
    use=[]
    for h,g in d.groupby(d.mjd.round(6)):
        j=g.index.to_numpy()
        u=predict(pts,tdb(d.mjd.to_numpy()[j[:1]])-epoch,obs2[j[:1]])[0][:,0]
        gap,k=cKDTree(u).query(data[j])
        near=gap*AS<140
        if near.any():
            b=g[near].copy()
            b['gap']=gap[near]*AS
            b['idx']=k[near]
            use.append(b)
    if not use:return pd.DataFrame()
    q=pd.concat(use).copy()
    print('window',len(d),len(q),flush=True)
    out=[]
    for j in range(0,len(q),270):
        h=q.iloc[j:j+270].copy()
        ii=h.index.to_numpy()
        def add(a,b):
            return np.concatenate([np.broadcast_to(a,(len(h),)+a.shape),b[:,None]],axis=1)
        t=add(tt,tdb(h.mjd.to_numpy())-epoch)
        o=add(obs,obs2[ii])
        v=add(truth,data[ii])
        f,rms=refine(pts[h.idx.to_numpy()],t,o,v)
        h['loss']=rms
        h[statecols]=f
        out.append(h[(rms<.36)&negative(f)])
    return pd.concat(out).sort_values('loss')

def solve(x,s,h,d,save):
    if not len(h):return
    g=Gravity(49000.,63000.)
    rows=[]
    t=d.mjd.to_numpy()
    codes=d.code.to_numpy('S3')
    vecs=vec(d.ra,d.dec)
    for j,r in h.drop_duplicates('id').head(350).iterrows():
        if (ROOT/'halt').exists() or (home/'stop').exists():return
        y=d[d.id==r.id]
        z=pd.concat([x,y],ignore_index=True)
        f=Fit(z.mjd,z.code.to_numpy(),z.ra,z.dec,z.sig,epoch=s.epoch.iat[0])
        f.g=g
        try:f.solve(r[statecols].to_numpy(float))
        except (ValueError,RuntimeError,ArithmeticError,np.linalg.LinAlgError):continue
        el=elements(f.state)
        if el['e']>=1. or el['q']<12 or f.chi2>60.:continue
        u,c,_=f.predict(t,codes)
        a=vec(*u.T)
        proj=(basis(a)[:,:2]@(vecs-a)[:,:,None])[:,:,0]*AS
        cov=c+np.eye(2)*(.16**2+d.sig.to_numpy()[:,None,None]**2)
        score=np.sqrt((proj[:,None,:]@np.linalg.inv(cov)@proj[:,:,None])[:,0,0])
        gap=norm(proj)
        ids=np.flatnonzero((d.id!=r.id)&(abs(d.mjd-r.mjd)>.001))
        k=ids[np.argmin(score[ids])] if len(ids) else j
        rows.append(dict(seed=r.id,mjd=r.mjd,n=len(y),V=r.V,loss=r.loss,rms=f.rms,chi=f.chi2,
            other=d.id.iat[k],diff=t[k]-r.mjd,score=score[k],gap=gap[k],H=x.V.median()-10*np.log10(el['r']),
            epoch=f.epoch,**el,**dict(zip(statecols,f.state))))
    if rows:
        z=pd.DataFrame(rows).sort_values('score')
        z.to_csv(save,index=False)
        print(z[['seed','n','V','H','chi','rms','q','other','diff','score','gap']].head(6).round(4).to_string(index=False),flush=True)
    print('solutions',len(rows),flush=True)

def run(kind):
    x,_,_,_=inputs()
    s=pd.read_csv(p/'constrained.csv')
    s=s[s.delta<14]
    d=tracklets() if kind=='itf' else alerts()
    d=d[d.V.isna()|d.V.between(20.65,24.45)].reset_index(drop=True)
    h=search(x,s,d)
    if len(h):
        h.to_csv(home/(kind+'-proposals.csv'),index=False)
        solve(x,s,h,d,home/(kind+'-fits.csv'))
if __name__=='__main__':run(sys.argv[1])
