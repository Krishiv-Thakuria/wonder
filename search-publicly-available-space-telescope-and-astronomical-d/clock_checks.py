"""Period aliases, alternating events and changes of position across sectors."""
from clocks import *
from fields_irsa import catalogs
from dip_origin import locate
from astropy.time import Time

HOST={MONO:5431798242508775040,REPEAT:5564932779755850496}


def aliases(d,curves,b):
    primary=d[(d.secondary==0)&d.used]
    start=primary.center.min()
    span=primary.center.max()-start
    # Require a constant clock matching all primary centers to 30 min.
    # Submultiples predict extra deep eclipses. Check actual phase coverage.
    periods=span/np.arange(1,int(span/2)+1)
    delta=(primary.center.to_numpy()[:,None]-start+periods/2)%periods-periods/2
    keep=periods[np.max(abs(delta),axis=0)<30/1440]
    print('periods left by primary timings only (>=2 days)',keep)
    for p in keep:
        expected=[]
        for s,(t,y) in curves.items():
            for n in range(int(np.floor((t.min()-start)/p)),int(np.ceil((t.max()-start)/p))+1):
                tc=start+n*p
                if abs(((tc-b[0]+b[1]/2)%b[1])-b[1]/2)<.1:continue
                on=abs(t-tc)<.06
                off=(abs(t-tc)>.2)&(abs(t-tc)<.35)
                if on.sum()<4 or off.sum()<12:continue
                expected.append((s,tc,np.median(y[off])-np.median(y[on])))
        if expected:print('shorter alias',p,'extra centers',len(expected),'median depth',np.median(np.array(expected)[:,2]))


def parity_and_second(d,curves,b):
    # Detect alternating primary depths and a missed secondary. Per-event
    # local paired contrasts and a separate midpoint test, within sector.
    t0,p=b
    out=[]
    for s,(t,y) in curves.items():
        cy=np.rint((t-t0)/p).astype(int)
        rows=[]
        for n in np.unique(cy):
            def loss(phase):
                dt=(t-t0-(n+phase)*p)*24
                a=abs(dt)<.65
                l=(dt>-4.5)&(dt<-2.5)
                r=(dt>2.5)&(dt<4.5)
                if min(a.sum(),l.sum(),r.sum())<2:return np.nan
                return .5*(np.mean(y[l])+np.mean(y[r]))-np.mean(y[a])
            rows.append(dict(cycle=n,parity=n%2,depth=loss(0),second=loss(.5)))
        q=pd.DataFrame(rows)
        g=q.groupby('parity').depth
        h=np.nanmedian(q.depth)
        out.append(dict(sector=s,n=q.depth.count(),depth=h,
                       odd_minus_even=(g.mean()[1]-g.mean()[0])/h,err=np.linalg.norm(g.sem())/h,
                       midway=np.nanmean(q.second)/h,miderr=q.second.sem()/h))
    a=pd.DataFrame(out)
    print(a.round(4).to_string(index=False))
    for col,err in [('odd_minus_even','err'),('midway','miderr')]:
        z=a[[col,err]].dropna()
        print(col,np.average(z[col],weights=z[err]**-2),np.sum(z[err]**-2)**-.5)
    return a


def center(tic,sec,b,secondary,catalog):
    with fits.open(cutout(tic,sec)) as h:
        w=WCS(h[2].header,naxis=2)
        v=h[1].data
        t=v['TIME']
        flux=v['FLUX'].astype(float)
        ok=(v['QUALITY']==0)&np.isfinite(t)&np.isfinite(flux).all(axis=(1,2))
        t=t[ok]
        image=flux[ok]
    offset=b[2] if secondary else 0
    dt=(t-b[0]+offset+b[1]/2)%b[1]-b[1]/2
    width=(.12 if secondary else .065) if tic==MONO else .033
    on=abs(dt)<width
    left=(dt<-width*3)&(dt>-width*5)
    right=(dt>width*3)&(dt<width*5)
    if min(on.sum(),left.sum(),right.sum())<4:return None
    # Reject unmatched wings with short coverage. Remove spatially common sky.
    image-=np.median(image,axis=0)
    image-=np.median(image,axis=(1,2))[:,None,None]
    diff=.5*(np.median(image[left],axis=0)+np.median(image[right],axis=0))-np.median(image[on],axis=0)
    diff-=np.median(diff)
    x,y,width,peak,base=locate(diff)
    obs=catalog[catalog.xrow_01==tic].copy()
    from field import target
    wd_id=target(tic,{MONO:99,REPEAT:109}[tic]).GaiaEDR3
    years=2000+(np.median(t[on])+5455)/365.25-2016
    ra=obs.ra+years*obs.pmra.fillna(0)/3.6e6/np.cos(np.deg2rad(obs.dec))
    dec=obs.dec+years*obs.pmdec.fillna(0)/3.6e6
    obs['x'],obs['y']=w.world_to_pixel_values(ra.to_numpy(),dec.to_numpy())
    obs['dist']=np.hypot(obs.x-x,obs.y-y)
    wd=obs[obs.source_id==wd_id].iloc[0]
    source=obs[obs.source_id==HOST[tic]].iloc[0]
    row=dict(aperture=tic,sector=sec,secondary=secondary,wd_pixels=wd.dist,host_pixels=source.dist,
             n_center=on.sum(),left=left.sum(),right=right.sum(),peak=peak,width=width,
             x=x,y=y,wd_x=wd.x,wd_y=wd.y,src_x=source.x,src_y=source.y)
    return row,diff


def images(tic,d,b):
    c=catalogs()
    out={}
    for s,secondary in d[d.used].groupby(['sector','secondary']).groups:
        z=center(tic,s,b,secondary,c)
        if z is not None:out[s,secondary]=z
    q=pd.DataFrame([a[0] for a in out.values()])
    print(q[['sector','secondary','wd_pixels','host_pixels','n_center','peak']].round(3).to_string(index=False))
    return q,out


def predict_2027(tic,b,cov):
    # These are barycentric dates, not site-specific local times.
    low=Time("2027-01-01",scale="tdb").jd-2457000
    high=Time("2027-04-01",scale="tdb").jd-2457000
    for n in range(int((low-b[0])/b[1])-1,int((high-b[0])/b[1])+3):
        for delta in ([0,-1] if len(b)==3 else [0]):
            x=np.array([1.,n,delta])[:len(b)]
            event=x@b
            if low<=event<high:
                yield dict(host=44691315 if tic==MONO else 22868360,cycle=n,
                         event='primary' if delta==0 else 'secondary',
                         BJD_TDB=event+2457000,formal_minutes=np.sqrt(x@cov@x)*1440)


def prepare_results():
    results={}
    rows=[]
    im=[]
    for key in [MONO,REPEAT]:
        d,curves,b,cov=report(key)
        if key==MONO:aliases(d,curves,b)
        else:parity_and_second(d,curves,b).to_csv(RESULT/'alternation.csv',index=False)
        rows.append(d)
        q,z=images(key,d,b)
        im.append(q)
        results[key]=d,curves,b,cov,z
    pd.concat(rows).to_csv(RESULT/'eclipse_times.csv',index=False,float_format='%.12g')
    pd.concat(im).to_csv(RESULT/'eclipse_positions.csv',index=False,float_format='%.10g')
    frames=[pd.DataFrame(predict_2027(k,v[2],v[3])) for k,v in results.items()]
    pd.concat(frames).sort_values('BJD_TDB').to_csv(RESULT/'forecasts.csv',index=False,float_format='%.15g')
    return results


if __name__=='__main__':prepare_results()
