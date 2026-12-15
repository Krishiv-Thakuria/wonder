"""Find other dates using a measured topocentric angular velocity."""
from rubin_patch import *
from anchors import Arc
from sky import dtype,dot,unit,SYSTEM,tdb,DATA,elements
from pathlib import Path
from season_fifth import predict,negative
from scipy.spatial import cKDTree
from ztf_extra import cols


def arc(d):
    x=np.zeros(len(d),dtype=dtype)
    x['code']=b'X05'
    x['mjd']=d.utc
    for k in ['ra','dec']:x[k]=d[k]
    a=Arc(x)
    a.sig[:]=.10
    return a


def screen(x,d):
    # For the measured motion at x and each trial second date calculate
    # the allowed range under barycentric escape speed and apparent acceleration.
    t=d.utc.values
    dt=t-x.mjd
    b=basis(vec(x.ra,x.dec))
    obs=observer(t,'X05')@b.T
    now=observer(np.array([x.mjd]),x.code)[0]@b.T
    v=vec(d.ra,d.dec)@b.T
    h=v[:,:2]/v[:,2:]
    delta=obs[:,:2]-now[:2]-obs[:,2:]*h
    inv=np.clip(-dot(delta,h)/np.maximum(dot(delta,delta),1.e-14),1/(x.rmax+4),1/max(x.rmin-4,25.))
    speed=norm((h+delta*inv[:,None])/dt[:,None])
    good=speed<1.45*np.sqrt(2*SYSTEM)*inv**1.5+4./AS/abs(dt)
    v0=np.array([x.vx,x.vy])
    ref=np.array([x.refx,x.refy])
    # The scalar inverse distance minimizing barycentric speed can differ
    # from the one minimizing residuals. Scan the remaining one dimension.
    q=d.iloc[np.flatnonzero(good)].copy()
    if not len(q):return q
    a=h[good]/dt[good,None]*(AS/24.)
    e=delta[good]/dt[good,None]*(AS/24.)
    j=np.geomspace(1./min(x.rmax+5.,500.),1./max(25.,x.rmin-5.),180)
    v=a[:,None,:]+e[:,None,:]*j[None,:,None]
    ok=norm(v)<1.21*np.sqrt(2*SYSTEM)*j**1.5*(AS/24)+.04
    score=norm(v-v0+(ref+now[2]*v0)*j[None,:,None])
    q['score']=np.min(np.where(ok,score,np.inf),axis=1)
    return q[q.score<4*x.err+.09]


def pairs(x,d):
    a=d[d.oid==int(x.name)].copy()
    if len(a)<2:return []
    f=d[abs(d.utc-x.mjd).between(.45,80.)&(abs(d.V-x.mag)<1.1)]
    if not len(f):return []
    b=screen(x,f)
    proposals=[]
    for oid,q in b.groupby('oid'):
        # If a published association recurs on different days, use each day singly.
        for day,y in q.groupby(q.utc.astype(int)):
            u=pd.concat([a,y],ignore_index=True)
            m=arc(u)
            z=np.geomspace(max(26.,x.rmin-4),min(500.,x.rmax+5),440)
            zdot=np.linspace(-1,1,17)[:,None]*np.sqrt(2*SYSTEM/z)
            s,c,rms=m.profile(z,zdot)
            ok=negative(s)&(rms<.18)&(c<max(18.,len(u)*4))
            if not ok.any():continue
            use=s[ok]
            best=use[c[ok].argmin()]
            r=norm(use[:,:3])
            h=np.median(u.V)-10*np.log10(norm(best[:3]))
            result=dict(first=x.name,second=str(oid),day=day,n=len(u),mjd=x.mjd,delta=y.utc.mean()-x.mjd,
              lo=r.min(),hi=r.max(),r=norm(best[:3]),H=h,rms=rms[ok].min(),epoch=m.epoch,
              ids=' '.join(u.measurement_id.astype(str)),**dict(zip(cols,best)))
            proposals.append((result,m,use))
    return proposals


def third(x,data,entry):
    row,m,s=entry
    b=data[(abs(data.V-x.mag)<1.3)&(abs(data.utc-x.mjd)>.4)&(abs(data.utc-x.mjd-row['delta'])>.4)].copy()
    if not len(b):return []
    sols=[]
    for day,y in b.groupby(b.utc.astype(int)):
        # Sample multiple midpoints when needed, then project to the exact visit.
        t=np.array([y.utc.mean()])
        h=predict(s,tdb(t)-m.epoch,observer(t,'X05'))[0][:,0]
        dist,ix=cKDTree(h).query(vec(y.ra,y.dec))
        for r in y.iloc[np.flatnonzero(AS*dist<8+8*24*np.ptp(y.utc))].itertuples():
            t=np.array([r.utc])
            u=predict(s,tdb(t)-m.epoch,observer(t,'X05'))[0][:,0]
            mis=AS*norm(u-vec(r.ra,r.dec))
            k=mis.argmin()
            if mis[k]>6:continue
            rec=row.copy()
            rec.update(dict(third=str(r.oid),measurement=str(r.measurement_id),date=r.utc,miss=mis[k],r3=norm(s[k,:3]),
                     **dict(zip(cols,s[k]))))
            sols.append(rec)
    return sols


def search(x,d,w):
    p=pairs(x,d)
    print('group',x.name,'n',len(d),'dates',d.utc.astype(int).nunique(),'pairs',len(p),flush=True)
    if not p:return
    z=pd.DataFrame([r[0] for r in p])
    z.to_csv(w/'pairs.csv',index=False)
    print(z[['second','delta','n','lo','r','hi','H','rms']].round(3).head(12).to_string(index=False),flush=True)
    result=[a for q in p for a in third(x,d,q)]
    if result:
        h=pd.DataFrame(result)
        print('thirds',len(h),flush=True)
        print(h[['second','third','date','miss','r3']].round(4).head(12).to_string(index=False),flush=True)
        h.to_csv(w/'third.csv',index=False)


def local(x,d):
    q=x.name
    tab=[d[['oid','measurement_id','utc','ra','dec','V']].copy()]
    for i,(a,b) in enumerate(cones()):
        if AS*norm(vec(a,b)-vec(x.ra,x.dec))>3.6*3600:continue
        for p in (DATA/'fink').glob(f'cone{i}_*/alerts.csv'):
            if p.stat().st_size<100:continue
            y=pd.read_csv(p)
            u=y[['diaObjectId','diaSourceId','mjd','ra','dec','V']].copy()
            u.columns=tab[0].columns
            tab.append(u)
    return pd.concat(tab,ignore_index=True).drop_duplicates('measurement_id')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--local',action='store_true')
    p.add_argument('keys',nargs='*',type=int)
    a=p.parse_args()
    obs,z,d=survey(200,look=False)
    obs=obs.set_index('name')
    for name in (a.keys or focus):
        x=obs.loc[str(name)]
        w=base/('loc' if a.local else 'arc')/str(name)
        w.mkdir(exist_ok=True,parents=True)
        u=local(x,d) if a.local else region_data(x)
        search(x,u,w)
