"""Link three independently grouped nights using topocentric parallax curvature."""
from decam_vrcampaign import *
from sky import observer,tdb,dot,SYSTEM,basis,lonlat
from itertools import combinations

def read(p):
    d=pd.read_csv(p/'catalog.csv.gz')
    d=d[(d.fwhm<3.6)&(d.fwhm>.32)&(d.bsemi>d.asemi*.46)&(d.vrerr<=.29)].copy()
    d['night']=(d.mjd-.6).astype(int)
    d['mid']=d.mjd+20./86400.
    return d.sort_values('mid').reset_index(drop=True)

def search(p):
    d=read(p)
    a=vec(d.ra,d.dec)
    v=d.vrmag.to_numpy()
    t=d.mid.to_numpy()
    o=observer(t,'W84',True)
    days={i:g.index.to_numpy() for i,g in d.groupby('night')}
    trees={i:cKDTree(a[g]) for i,g in days.items()}
    print('groups',len(d),'per night',dict((int(i),len(g)) for i,g in days.items()),flush=True)
    if len(days)<3:return pd.DataFrame()
    frames=[]
    total,pairs=0,0
    for i,j,k in combinations(days,3):
        if stop():raise SystemExit
        first,last=days[i],days[k]
        # Endpoint velocity must allow at least one distance at subescape speed.
        hits=trees[k].query_ball_point(a[first],(k-i+.45)*160/AS)
        ii=np.repeat(first,list(map(len,hits)))
        if not len(ii):continue
        jj=last[np.concatenate(hits).astype(int)]
        total+=len(ii)
        dv=abs(v[ii]-v[jj])
        dt=t[jj]-t[ii]
        speed=AS*norm(a[ii]-a[jj])/dt
        ok=(dv<1.04)&(speed>5.8)&(speed<153.)
        ii,jj,dt=ii[ok],jj[ok],dt[ok]
        if not len(ii):continue
        po=dot(o,a)
        proj=o-po[:,None]*a
        du=(a[jj]-a[ii])/dt[:,None]
        shift=(proj[jj]-proj[ii])/dt[:,None]
        best=np.full(len(ii),np.inf)
        low=np.zeros(len(ii))
        high=low.copy()
        for r in np.geomspace(26.,275.,95):
            tang=norm(r*du+shift)*np.sqrt(r/(2*SYSTEM))
            best=np.minimum(best,tang)
            passing=tang<1.16
            low[(low==0)&passing]=r
            high[passing]=r
        ok=best<1.16
        l,h=low[ok],high[ok]
        ii,jj,dt=ii[ok],jj[ok],dt[ok]
        if not len(ii):continue
        pairs+=len(ii)
        times=t[days[j]]
        center=times.mean()
        epoch=observer(np.array([center]),'W84',True)[0]
        # Interpolate barycentric directions, subtracting the observer only
        # after interpolation. Evaluate the curvature band at the middle night.
        lam=((center-t[ii])/dt)[:,None]
        obs=(1.-lam)*o[ii]+lam*o[jj]-epoch
        linear=(1.-lam)*a[ii]+lam*a[jj]
        u=unit(linear+obs/l[:,None])
        w=unit(linear+obs/h[:,None])
        middle=(u+w)*.5
        radius=norm(u-w)*.5+(max(abs(times-center))*158.+3.2)/AS
        cand=trees[j].query_ball_point(middle,radius)
        ids=np.repeat(np.arange(len(ii)),list(map(len,cand)))
        if not len(ids):continue
        m=days[j][np.concatenate(cand).astype(int)]
        x=ii[ids];y=jj[ids]
        lam=((t[m]-t[x])/(t[y]-t[x]))[:,None]
        delta=(1.-lam)*o[x]+lam*o[y]-o[m]
        delta-=dot(delta,a[m])[:,None]*a[m]
        diff=a[m]-unit((1.-lam)*a[x]+lam*a[y])
        gamma=np.clip(dot(delta,diff)/np.maximum(dot(delta,delta),1.e-20),1./h[ids],1./l[ids])
        err=AS*norm(diff-delta*gamma[:,None])
        mag=np.ptp(np.c_[v[x],v[m],v[y]],axis=1)
        good=(mag<1.04)&(err<1.45)
        for q in np.flatnonzero(good):
            b=np.array([x[q],m[q],y[q]])
            z=d.iloc[b]
            frames.append(dict(ids=' '.join(z.id),n=z.ndet.sum(),span=t[y[q]]-t[x[q]],V=np.median(v[b])+.1,
                spread=mag[q],gap=err[q],low=l[ids[q]],high=h[ids[q]],best=1./gamma[q],speed=best[ok][ids[q]]))
    print('near',total,'feasible',pairs,'triples',len(frames),flush=True)
    return pd.DataFrame(frames)

def local(p):
    if (p/'searched').exists():return
    print('tile',p.name,flush=True)
    b=search(p)
    if len(b):
        b=b.sort_values('gap')
        b.to_csv(p/'triples.csv',index=False)
        print(b.head(4).round(4).to_string(index=False),flush=True)
    (p/'searched').touch()
def live(minutes=155):
    end=time.monotonic()+minutes*60
    while time.monotonic()<end and not stop():
        for f in sorted(root.glob('*/catalog.csv.gz')):
            if stop():return
            local(f.parent)
        time.sleep(56)
if __name__=='__main__':live()
