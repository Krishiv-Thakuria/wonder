"""Estimate the angular displacement hidden in the catalog groups and compare it with annual parallax."""
from decam_colorbulk import *
from sky import observer,unit,lonlat,SYSTEM
def rates(d,a):
    # Fit in the tangent plane centered on each group's catalog mean.
    x=d.set_index('id')
    a=a.sort_values('mjd').reset_index(drop=True)
    u=vec(a.ra,a.dec)
    obs=observer(a.mjd.to_numpy(),'W84')
    rows=[]
    for name,ix in a.groupby('objectid').indices.items():
        p=x.loc[name]
        b=a.iloc[ix]
        if len(b)!=p.ndet or set(b.expnum)!=set(map(int,p.exposures.split())):continue
        weight=1./b.sig.to_numpy()**2
        mid=np.average(b.mjd,weights=weight)
        hour=(b.mjd.to_numpy()-mid)*24.
        mean=unit(np.average(u[ix],axis=0,weights=weight))
        B=basis(mean)[:2].T
        xy=AS*(u[ix]-mean)@B
        j=weight*hour
        den=j@hour
        v=j@xy/den
        reflex=-AS*(j@(obs[ix]-obs[ix[0]]))@B/den
        delta=xy-hour[:,None]*v
        smooth=(weight@np.sum(delta*delta,axis=1))/max(1.,2*len(b)-4)
        err=np.sqrt(max(1.,smooth)/den)
        sig=norm(v)/err
        r=np.geomspace(31.,880.,320)
        dv=norm(v-reflex/r[:,None])
        esc=AS*np.sqrt(2.*SYSTEM/r)/r/24.
        loss=np.maximum(0.,dv-esc)/err
        H=p.V-10*np.log10(r)
        ok=(loss<2.7)&(H<5.5)
        best=np.argmin(np.where(H<5.5,loss,np.inf))
        ra,dec=lonlat(mean)
        rows.append(dict(id=name,mjd=mid,ra=ra,dec=dec,V=p.V,width=p.width,ndet=p.ndet,span=np.ptp(hour),
                 vx=v[0],vy=v[1],lever=np.sqrt(np.sum(hour**2)),rms=np.sqrt(np.mean(norm(delta)**2)),err=err,
                 smooth=smooth,sig=sig,dx=reflex[0],dy=reflex[1],speed=norm(v),dot=reflex@v,loss=loss[best],
                 distance=r[best],lo=min(r[ok]) if ok.any() else np.nan,hi=max(r[ok]) if ok.any() else np.nan))
    return pd.DataFrame(rows)
def show(i,ex):
    z=load(i,ex)
    if z is None:return
    d,a=z
    b=rates(d,a)
    print('field',i,'groups',len(d),'measurements',len(a),'reconstructed',len(b),'significant',sum(b.sig>3),'pass',sum((b.sig>3)&(b.loss<2.7)))
    print(b[(b.loss<2.7)&(b.smooth<7)].nlargest(6,'sig')[['id','mjd','V','ndet','span','vx','vy','sig','speed','loss','lo','hi']].round(3).to_string(index=False))
    b.to_csv(work/f'{i:03d}'/'rates.csv',index=False)
    return b
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',type=int,nargs='+')
    ex=all_visits()
    for i in p.parse_args().fields:show(i,ex)
