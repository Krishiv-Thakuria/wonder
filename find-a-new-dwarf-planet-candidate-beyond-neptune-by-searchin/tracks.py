"""Build single-night attributables from optical rows of the MPC ITF."""
import numpy as np
import pandas as pd
from sky import DATA, AS, observer, vec, basis, rows, norm

def tracklets(obs,ultra=False,extra=False,distant=False):
    # No assumptions about name reuse across observatories or dates. Split
    # visits at 12 h gaps, then reject any chain spanning more than 15 h.
    i=np.lexsort((obs['mjd'],obs['code'],obs['name']))
    t=obs['mjd'][i]
    split=np.diff(t)>.5
    for key in ['code','name']:
        a=obs[key][i]
        split|=a[:-1]!=a[1:]
    start=np.r_[0,np.flatnonzero(split)+1]
    n=np.diff(np.r_[start,len(t)])
    dt=24*(t[start+n-1]-t[start])
    ok=(n>=2)&(dt>.06)&(dt<15)&(t[start]>=35000)
    if ultra:
        ok=(n>=2)&(dt>.01)&(dt<=.06)&(t[start]>=48000)&(obs['code'][i[start]]!=b'705')
    if extra:ok=(n>=2)&(dt>.01)&(dt<=.06)&(t[start]>=48000)
    if distant:ok=(n>=2)&(dt>.01)&(dt<15)&(t[start]>=48000)
    first=i[start[ok]]
    last=i[(start+n-1)[ok]]
    # Cheap screen at ~1.5 times a bound body's maximal 30 au motion.
    v1=vec(obs[first]['ra'],obs[first]['dec'])
    v2=vec(obs[last]['ra'],obs[last]['dec'])
    good=norm(v2-v1)*AS<8*dt[ok]+1.5
    print(f'{len(start)} groups, {ok.sum()} with cadence, {good.sum()} slow endpoints',flush=True)
    start=start[ok][good]
    n=n[ok][good]
    ix=np.arange(n.sum())+np.repeat(start-(n.cumsum()-n),n)
    obsid=i[ix]
    r=obs[obsid]
    k=np.repeat(np.arange(len(n)),n)
    def sumby(x):
        return np.bincount(k,weights=x,minlength=len(n))
    mid=sumby(r['mjd'])/n
    h=(r['mjd']-mid[k])*24
    x0=obs['ra'][i[start]]
    x=(r['ra']-x0[k]+180)%360-180
    ra=(x0+sumby(x)/n)%360
    dec=sumby(r['dec'])/n
    x=((r['ra']-ra[k]+180)%360-180)*np.cos(np.deg2rad(dec[k]))*3600
    y=(r['dec']-dec[k])*3600
    wt=sumby(h*h)
    vx=sumby(x*h)/wt
    vy=sumby(y*h)/wt
    rms=np.sqrt(sumby((x-h*vx[k])**2+(y-h*vy[k])**2)/n)
    m=r['mag'].astype(float)
    m[(m<5)|(m>32)]=np.nan
    mag=sumby(np.nan_to_num(m))/np.maximum(1,sumby(np.isfinite(m)))
    first=obs[i[start]]
    df=pd.DataFrame(dict(start=n.cumsum()-n,n=n,name=np.char.strip(first['name']).astype(str),
                         code=first['code'].astype(str),mjd=mid,ra=ra,dec=dec,mag=mag,
                         hours=dt[ok][good],rms=rms,vx=vx,vy=vy,lever=np.sqrt(wt)))
    df['speed']=np.hypot(vx,vy)
    speeds=(df.speed<8)
    if distant:speeds=np.isfinite(df.speed)
    if extra:speeds=(speeds==(df.code=='705'))
    return df[(df.rms<.65)&speeds&(df.name!='')].reset_index(drop=True),obsid

def reflex(df,low=28,high=400):
    """Fit projected observer velocity, retaining the allowed transverse speed
    of the object at each trial distance. Velocities in arcsec/hour."""
    t=df.mjd.to_numpy()
    st=df.code.to_numpy()
    b=basis(vec(df.ra.to_numpy(),df.dec.to_numpy()))[:,:2]
    dt=df.hours.to_numpy()/48
    dv=observer(t+dt,st,True)-observer(t-dt,st,True)
    ref=-np.einsum('ijk,ik->ij',b,dv)*AS/(48*dt[:,None])
    vel=df[['vx','vy']].to_numpy()
    err=np.maximum(np.where(np.isin(st,['X05','W84','T14','568','F51','F52']),.14,.25),df.rms.to_numpy())/df.lever.to_numpy()
    # Outside the solar system's escape envelope by no more than ~3 sigma.
    r=np.geomspace(low,high,200)
    mis=np.hypot(vel[:,0,None]-ref[:,0,None]/r,vel[:,1,None]-ref[:,1,None]/r)
    gap=mis-(AS/24*np.sqrt(2*.000296/r)/r)
    allowed=gap<3*err[:,None]+.04
    df=df.copy()
    df['err']=err
    df['refx'],df['refy']=ref.T
    df['best']=r[mis.argmin(axis=1)]
    df['rmin']=r[np.argmax(allowed,axis=1)]
    df['rmax']=r[-1-np.argmax(allowed[:,::-1],axis=1)]
    df['signif']=df.speed/err
    return df[allowed.any(axis=1)].reset_index(drop=True)

def group_rows(df,obsid,idx):
    records=[]
    for j in idx:
        s,n=df.loc[j,['start','n']].astype(int)
        records.extend(obsid[s:s+n])
    return rows()[records]

def load():
    return pd.read_csv(DATA/'tracks.csv',dtype={'code':str,'name':str},keep_default_na=False),np.load(DATA/'obsid.npy')

def main():
    df,idx=tracklets(rows())
    print(len(df),'slow linear tracks',flush=True)
    frames=[reflex(df.iloc[k:k+10000]) for k in range(0,len(df),10000)]
    df=pd.concat(frames,ignore_index=True)
    print(len(df),'plausible; significance counts',df.signif.gt(3).value_counts().to_dict())
    print(df.groupby('code').size().nlargest(15))
    print(df[df.signif>3].groupby('code').size().nlargest(15))
    print(df[(df.signif>3)&(df.rmin>52)].sort_values('signif',ascending=False).head(12).round(3).to_string(index=False))
    df.to_csv(DATA/'tracks.csv',index=False)
    np.save(DATA/'obsid.npy',idx)

if __name__=='__main__': main()
