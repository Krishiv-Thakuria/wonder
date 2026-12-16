"""Unpack the short exposures and look for independent support or faster motion."""
from rubin_burstfit import *
from pixels import project
from scipy.optimize import least_squares

def fast(z,r):
    t=(z.mjd.to_numpy()-r.mjd)*24.
    p=project(z[['ra','dec']].to_numpy(),[r.ra,r.dec])
    d=norm(p)
    dm=abs(z.V.to_numpy()-r.V)
    candidates=np.flatnonzero((abs(t)>.038)&(d<90*abs(t))&(d>6*abs(t))&(dm<1.0))
    best=None
    for j in candidates:
        rate=p[j]/t[j]
        ok=(norm(p-t[:,None]*rate)<.69)&(dm<1.17)
        if ok.sum()<4:continue
        for _ in range(3):
            if ok.sum()<4:break
            model=np.c_[np.ones(len(t)),t]
            co=np.linalg.lstsq(model[ok],p[ok],rcond=None)[0]
            gap=norm(p-model@co)
            ok=(gap<.36)&(dm<1.1)
        if ok.sum()<4 or norm(co[0])>.35 or norm(co[1])<6.5:continue
        length=np.ptp(t[ok])
        merit=ok.sum()*min(.42,length)
        if best is None or merit>best[0]:
            best=(merit,z[ok],norm(co[1]),length,np.sqrt(np.mean(gap[ok]**2)),norm(co[0]))
    return best

def audit(q):
    b=pd.read_csv(q/'bins.csv.gz').set_index('group',drop=False)
    a=pd.read_csv(q/'members.csv.gz')
    t,ix=np.unique(a.mjd.to_numpy(),return_inverse=True)
    o=observer(t,'X05')
    u=vec(a.ra,a.dec)
    tree=cKDTree(u)
    raw=pd.read_csv(q/'fit.csv').sort_values('H')
    folder=q/'reviews'
    folder.mkdir(exist_ok=True)
    rows=[]
    for r in raw[raw.near>3].itertuples():
        if stop():return
        groups=list(map(int,r.groups.split()))
        y=a[a.group.isin(groups)].sort_values('mjd').copy()
        y['sig']=np.hypot(y.sig,.064)
        if len(y)>192:continue
        bounds=(max(26.,r.r*.855),min(400.,r.r*1.18))
        s=profile(y,nr=480,nv=27,bounds=bounds,site='X05')
        if not len(s):continue
        h=s.iloc[0]
        sky=predict(s[statecols].to_numpy()[:1],tdb(t)-h.epoch,o)[0][0]
        dist=norm(u-sky[ix])*AS
        z=a[(dist<.94)&(abs(a.V-y.V.median())<1.11)].copy()
        z['gap']=dist[z.index]
        path=folder/str(r.trial)
        path.mkdir(exist_ok=True)
        z.to_csv(path/'near.csv',index=False)
        y.to_csv(path/'input.csv',index=False)
        extra=z[~z.night.isin(y.night)]
        rates=[]
        for w in b.loc[groups].itertuples():
            ii=tree.query_ball_point(vec(w.ra,w.dec),320/AS)
            v=a.iloc[ii]
            v=v[(v.night==w.night)&(abs(v.V-w.V)<1.25)]
            p=fast(v,w)
            if p is None:continue
            merit,track,speed,span,rms,miss=p
            if not (track.group==w.group).any():continue
            rates.append((len(track),speed,span,rms,miss))
            track.to_csv(path/f'fast-{w.group}.csv',index=False)
        el=elements(h[statecols].to_numpy(float))
        rate=max(rates,default=(0,0,0,0,0))
        row=dict(trial=r.trial,N=len(y),days=r.days,r=h.r,H=h.H,rms=h.rms,chi=h.chi,q=el['q'],e=el['e'],
                 neighbours=len(z),extra=len(extra),other=extra.night.nunique(),conflict=rate[0],speed=rate[1],hours=rate[2],fgerr=rate[3],miss=rate[4])
        rows.append(row)
        if h.H<5.9:print(r.trial,len(y),round(h.H,2),round(h.r,2),round(h.rms,3),len(z),len(extra),rate[0],round(rate[1],2),round(rate[2],3),flush=True)
        if len(rows)%10==0:pd.DataFrame(rows).to_csv(folder/'review.csv',index=False)
    pd.DataFrame(rows).to_csv(folder/'review.csv',index=False)
if __name__=='__main__':audit(out/'cosmos')
