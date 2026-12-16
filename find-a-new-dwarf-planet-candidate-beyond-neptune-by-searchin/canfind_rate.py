"""Blind sensitivity screen on the 442830 delivered rows of the CANFind tracklets2 FITS."""
from canfind_survey import *
from sky import AS,observer,basis,vec,norm,SYSTEM
def screen(d,project=True):
    # Tracklets2 uses degrees/day for both components, and hours for the span.
    # Keep margins on the initial cuts. All rates are refit from individual detections downstream.
    vx=d.v_ra*150.
    if project:vx*=np.cos(np.radians(d.dec))
    speed=np.hypot(vx,d.v_dec*150)
    print('all',len(d),'below 6.7 arcsec/h',sum(speed<6.7),flush=True)
    q=d[(speed<6.7)&(d.measid.str.startswith('c4d.'))&(d.delta_mjd.between(.15,8.7))].copy()
    q['id']=q.index
    q['span']=q.delta_mjd.astype(float)
    q['speed']=speed.loc[q.index]
    mags=q[['g','r','i','z','y','vr']].to_numpy(float)
    bands=mags+np.array([-.3,.22,.55,.68,.77,.15])
    bands[(mags>27)|(mags<13)]=np.nan
    q['V']=pd.DataFrame(bands).median(axis=1).fillna(q.mag_auto.reset_index(drop=True)).to_numpy()
    q['width']=np.nan_to_num(pd.DataFrame(bands).max(axis=1)-pd.DataFrame(bands).min(axis=1))
    q['vx']=vx.loc[q.index]
    q['vy']=q.v_dec*150.
    v=q[['vx','vy']].to_numpy()
    a=q.mjd.to_numpy()
    # MJD is one sample within the tracklet. Use a centered interval.
    if project:a=a-q.span.to_numpy()/48.
    b=a+q.span.to_numpy()/24.
    dx=observer(b,'W84',True)-observer(a,'W84',True)
    u=vec(q.ra,q.dec)
    reflex=-AS*np.einsum('nij,nj->ni',basis(u)[:,:2],dx)/q.span.to_numpy()[:,None]
    q['dx'],q['dy']=reflex.T
    sig=np.sqrt(.04**2+(.225/q.span.to_numpy())**2)
    q['snr']=q.speed/sig
    r=np.geomspace(29.,980.,255)
    esc=AS*np.sqrt(2*SYSTEM/r)/r/24
    loss=norm(v[:,None]-reflex[:,None]/r[None,:,None])-esc
    H=q.V.to_numpy()[:,None]-10*np.log10(r)
    loss/=sig[:,None]
    good=(loss<2.6)&(H<5.7)
    q['loss']=np.where(H<5.7,loss,np.inf).min(axis=1)
    q['lo']=np.where(good,r,np.inf).min(axis=1)
    q['hi']=np.where(good,r,0.).max(axis=1)
    q['hmin']=q.V-10*np.log10(q.hi.clip(lower=1.))
    q['open']=(q.loss<2.6)&(q.snr>2.5)&(q.width<1.3)
    q=q.sort_values('snr',ascending=False)
    print('scanned',len(q),'rate',sum(q.loss<2.6),'selected',sum(q.open),'fields',q[q.open].pix.nunique(),flush=True)
    print(q[q.open][['id','measid','mjd','ra','dec','V','span','nmeas','vx','vy','snr','lo','hi','hmin','loss']].head(12).round(3).to_string(index=False),flush=True)
    return q
if __name__=='__main__':
    q=screen(read())
    q.to_csv(folder/'projected.csv.gz',index=False)
