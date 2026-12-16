"""Measure held-out September light with fixed forecasts and local translated paths."""
from decam_endpointlock import *
from sky import elements

def sample(w):
    p=w/'forecast'
    h=w/'astrometry'/'twonights'
    t=pd.read_csv(h/'plan.csv')
    y=pd.read_csv(p/'plan.csv')
    a=t.merge(y[['expnum','fwhm']],on='expnum',validate='one_to_one')
    a['reserved']=~a.expnum.isin([898789,898790,898791,898793,899120])
    a=a[a.expnum.map(lambda n:(p/f'{n}.fits').exists())].reset_index(drop=True)
    v=vec(a.ra,a.dec)
    off=controls()
    b=np.stack([response(p,r,v[[j]],off)[0] for j,r in a.iterrows()])
    a['score']=b[:,0]
    a['rank']=(b[:,1:]>=b[:,0,None]).sum(axis=1)
    print(a[['expnum','night','reserved','score','rank']].round(3).to_string(index=False))
    for group,d in [('reserved',a[a.reserved]),('first five',a[~a.reserved]),('all',a)]:
        if not len(d):continue
        m=np.clip(b[d.index],-5.,6.).mean(axis=0)
        print(group,len(d),'mean',round(m[0],3),'exceed',sum(m[1:]>=m[0]),'of',np.isfinite(m[1:]).sum(),flush=True)
    return a,b

def measure(w,a):
    p=w/'forecast'
    h=w/'astrometry'/'twonights'
    s=pd.read_csv(h/'family.csv').head(1)
    off=np.mgrid[-18:19,-18:19].reshape(2,-1).T*.03
    v=vec(a.ra,a.dec)
    rows=[]
    # Average within narrow time intervals before local centroiding.
    groups=a.night.astype(str)+np.where(a.mid.between(58754.,58754.158),'early','late')
    for label,b in a.groupby(groups):
        t=b.mid.mean()
        z=np.stack([response(p,r,v[[j]],off)[0] for j,r in b.iterrows()])
        mean=np.clip(z,-5.,7.).mean(axis=0)
        j=np.argmax(mean)
        u=predict(s[statecols].to_numpy(),tdb(np.array([t]))-s.epoch.iloc[0],observer(np.array([t]),'W84'))[0][0,0]
        shift=off[j]
        ra,dec=lonlat(unit(u+shift@basis(u)[:2]/AS))
        peak=mean[j]
        sigma=np.hypot(.1,.7*b.fwhm.median()/max(.5,peak*np.sqrt(len(b))))
        rows.append(dict(mjd=t,ra=ra,dec=dec,V=24.12,sig=sigma,n=len(b),peak=peak,
                  center=mean[len(mean)//2],dx=shift[0],dy=shift[1],exposures=' '.join(map(str,b.expnum))))
    return pd.DataFrame(rows)

def combined(w,a):
    q=measure(w,a)
    print('centroids',q.round(6).to_string(index=False),flush=True)
    d=pd.read_csv(w/'astrometry'/'motion.csv')
    q=q[(q.center>1.8)&(q.peak>2.)&(np.hypot(q.dx,q.dy)<.5)]
    x=pd.concat([d,q],ignore_index=True)
    b=constrained(x,36.,66.,710,37)
    r=b[b.delta<9]
    a=r.iloc[0]
    print('allowed',len(r),np.round([r.r.min(),r.r.max(),r.H.min(),r.H.max()],4))
    print('best constrained',a[['r','rms','chi','H']].round(5).to_dict())
    f=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=a.epoch,limits=(55000.,62000.)).solve(a[statecols].to_numpy(float))
    print('unconstrained',round(f.rms,4),{k:round(float(v),5) for k,v in elements(f.state).items()})
    print('nightly residuals',np.round(f.res[len(d):],4))
    return x,r,f

if __name__=='__main__':
    w=area/'4'/'106231_13010'/'broad'
    a,z=sample(w)
    combined(w,a)
