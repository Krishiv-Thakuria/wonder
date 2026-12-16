"""Measure linear motion and selection effects in the second processing of CANFind data."""
from canfind_profile import *
def rate(y,ex):
    x=y.sort_values('mjd').drop_duplicates('measid')
    h=x.mjd.to_numpy()
    weight=x.sig.to_numpy()**-2
    w=np.average(h,weights=weight)
    dt=24*(h-w)
    u=vec(x.ra,x.dec)
    v=unit(np.average(u,axis=0,weights=weight))
    b=basis(v)[:2].T
    xy=AS*(u-v)@b
    den=np.dot(weight,dt**2)
    if den<=0:return
    c=dt*weight/den
    vel=c@xy
    rr=xy-dt[:,None]*vel
    rms=np.sqrt(np.mean(norm(rr)**2))
    smooth=weight@norm(rr)**2/max(1,2*len(x)-4)
    err=np.sqrt(max(smooth,1)/den)
    ref=-AS*(c@observer(h,'W84'))@b
    r=1./np.linspace(1/29.,1/1000.,2300)
    o=observer(np.array([w]),'W84')[0]
    rho=np.sqrt(r**2-norm(o)**2+(o@v)**2)-o@v
    loss=(norm(vel-ref/rho[:,None])-AS*np.sqrt(2*SYSTEM/r)/rho/24)/err
    valid=loss<2.8
    m=x.V.median()
    dm=np.ptp(x.V.to_numpy())
    ra,dec=lonlat(v)
    fwhm=x.fwhm.to_numpy()/ex.fwhm.reindex(x.exposure).to_numpy()
    ok=np.all((fwhm>.48)&(fwhm<1.85))
    H=m-5*np.log10(r*rho)
    return dict(ra=ra,dec=dec,mjd=w,V=m,spread=dm,width=ok,flags=max(x['flags']),n=len(x),span=np.ptp(dt),vx=vel[0],vy=vel[1],
                ra0=ref[0],dec0=ref[1],sig=norm(vel)/err,err=err,rms=rms,smooth=smooth,rate_loss=loss.min(),
                lo=r[valid].min() if valid.any() else np.nan,hi=r[valid].max() if valid.any() else np.nan,
                hmin=H[valid].min() if valid.any() else np.nan,hmax=H[valid].max() if valid.any() else np.nan)
def audit(root=folder,ex=None):
    if ex is None:ex=all_visits()
    index=ex.set_index('exposure')
    tables=[]
    rates=[]
    for w in sorted(root.glob('cones-*')):
        if not (w/'measure.csv.gz').exists():continue
        d=pd.read_csv(w/'targets.csv').set_index('id')
        m=measurements(w,ex)
        tables.append(m)
        for track,x in m.groupby('track'):
            t=d.loc[track]
            if len(x)<3 or t.measid.strip() not in set(x.measid):continue
            # Select the closest per exposure, guarding against fixed neighbors.
            v=vec(t.ra,t.dec)
            xy=AS*(vec(x.ra,x.dec)-v)@basis(v)[:2].T
            resid=norm(xy-24*(x.start.to_numpy()-t.mjd)[:,None]*np.array([t.vx,t.vy]))
            z=x.assign(resid=resid).sort_values('resid').drop_duplicates('exposure')
            z=z[z.resid<.82]
            if len(z)<3 or np.ptp(z.mjd.to_numpy())<.004:continue
            r=rate(z,index)
            if r is None:continue
            r.update(id=track,source=w.name,measid=t.measid.strip(),expnums=' '.join(map(str,z.expnum)),ea=t.eb)
            rates.append(r)
    q=pd.DataFrame(rates).sort_values('sig',ascending=False)
    x=pd.concat(tables,ignore_index=True)
    print('raw',len(x),'reconstructed',len(q),'distinct',x.track.nunique())
    z=q[(q.smooth<4)&(q.sig>3.2)&(q.hmin<5.8)&(q.spread<1.55)]
    print('motion compatible',len(z),'PSF',sum(z.width))
    print(z[['id','n','mjd','ea','V','spread','span','sig','smooth','vx','vy','lo','hi','hmin','flags','width']].head(28).round(3).to_string(index=False))
    return q,x
if __name__=='__main__':
    q,m=audit()
    q.to_csv(folder/'measured.csv',index=False)
    m.to_csv(folder/'points.csv.gz',index=False)
