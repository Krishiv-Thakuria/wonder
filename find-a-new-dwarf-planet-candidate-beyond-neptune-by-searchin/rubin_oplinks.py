"""Solve perspective geometry over a long interval and seek a fourth Rubin night."""
from rubin_opposition import *
from known import Catalog


def range_sweep(x,h):
    u=x[:,1:3]
    t=x[:,0]
    o=x[:,3:5]-u*x[:,5:6]
    i,j,k=h[['i','j','k']].values.T
    dt=t[k]-t[i]
    frac=(t[j]-t[i])/dt
    d=u[j]-u[i]-frac[:,None]*(u[k]-u[i])
    par=o[i]+frac[:,None]*(o[k]-o[i])-o[j]
    drift=(frac*dt)[:,None]*(u[k]-u[j])
    # In the tangent plane let z be the depth at i and s the depth
    # derivative. Collinearity requires d*z = par + drift*s.
    den=np.maximum(1.e-12,dot(d,d))
    z=dot(d,par)/den
    a=dot(d,drift)/den
    u0=par-z[:,None]*d
    u1=drift-a[:,None]*d
    best=-dot(u0,u1)/np.maximum(dot(u1,u1),1.e-12)
    hi=np.sqrt(2*SYSTEM/np.maximum(26,h.z.values*.79))
    vz=np.c_[np.linspace(-1,1,23)[None,:]*hi[:,None],np.clip(best,-hi,hi)]
    # Near a parallax null, include the constrained depth from the
    # original speed-limited interval as a separate trial.
    depth=np.c_[z[:,None]+a[:,None]*vz,h.z.values]
    vz=np.c_[vz,np.zeros(len(i))]
    p,r=np.where((depth>26)&(depth<415))
    s=vz[p,r]
    z=depth[p,r]
    a,b,c=i[p],j[p],k[p]
    length=dt[p]
    err=norm(d[p]*z[:,None]-par[p]-drift[p]*s[:,None])/z
    x1=u[a]*z[:,None]+o[a]
    x2=u[c]*(z+s*length)[:,None]+o[c]
    vel=(x2-x1)/length[:,None]
    limit=np.sqrt(2*SYSTEM/z)
    use=(err<1.15)&(norm(vel)/AS<limit*1.08+.9*z/length/AS)&(abs(s)<1.1*limit)
    return p[use],x1[use],vel[use],z[use],s[use]


def fourth(d,x,h):
    idx=h[['i','j','k']].values
    p,xy,v,z,s=range_sweep(x,h)
    if not len(p):return set()
    tt=x[:,0]
    dates=tt.astype(int)
    m=np.median(x[idx,-1],axis=1)
    i=idx[p,0]
    nights=dates[idx[p]]
    found=set()
    for utc,q in d.groupby('utc'):
        k=q.index.to_numpy()
        here=k[0]
        active=np.flatnonzero((nights!=dates[here]).all(axis=1))
        if not len(active):continue
        elapsed=tt[here]-tt[i[active]]
        r=z[active]+s[active]*elapsed-x[here,5]
        model=(xy[active]+v[active]*elapsed[:,None]-x[here,3:5])/r[:,None]
        # Query the smaller set from the larger for fast sparse visits.
        w=cKDTree(model)
        lists=w.query_ball_point(x[k,1:3],1.7)
        for a,b in zip(k,lists):
            if not b:continue
            for j in np.unique(p[active[b]]):
                if abs(m[j]-x[a,-1])<1.25:found.add(tuple(sorted([*idx[j],a])))
    return found


def solve_long(d,links):
    cat=Catalog()
    results=[]
    from rubin_audit import geometry,predict
    t,o,u,w=geometry(d)
    for g in sorted(links):
        y=d.iloc[list(g)]
        if len(y.utc.astype(int).unique())<4:continue
        a=arc(y)
        a.sig[:]=.16
        f=a.grid(nr=570,nv=17)
        if f is None:continue
        st,c,rms,lo,hi=f
        if rms>.27:continue
        e=elements(st)
        if e['q']<7 or e['r']<28.:continue
        # Evaluate all same-season detections, including the endpoints'
        # nightly neighbors, using independent two-body propagation.
        sky=predict(st[None],t-a.epoch,o)[0][0][w]
        sep=AS*norm(u-sky)
        extra=d[(sep<.77)&(abs(d.V-y.V.median())<1.35)&(~d.index.isin(g))]
        ref=y.iloc[0]
        name,dis=cat.near(ref.utc,'X05',ref.ra,ref.dec,1)[0]
        record=dict(n=4,ids=' '.join(y.measurement_id.astype(str)),ra=ref.ra,dec=ref.dec,rms=rms,lo=lo,hi=hi,
            span=np.ptp(y.utc),epoch=a.epoch,H=y.V.median()-10*np.log10(e['r']),V=y.V.median(),near=name,sep=dis,
            extra=' '.join(extra.measurement_id.astype(str)),more=len(extra),newdays=extra[~extra.utc.astype(int).isin(y.utc.astype(int))].utc.astype(int).nunique(),
            **dict(zip(cols,st)),**e)
        results.append(record)
    return pd.DataFrame(results)


def run(i,f):
    w=stream/f'{i:03d}'
    if not (w/'sample.json').exists():return
    d,x,h=seeds(i,f)
    links=set()
    start=time.monotonic()
    for k in range(0,len(h),5000):
        links.update(fourth(d,x,h.iloc[k:k+5000]))
    print('fourth',i,len(h),len(links),'seconds',round(time.monotonic()-start,2),flush=True)
    t=solve_long(d,links) if links else pd.DataFrame()
    if len(t):
        print(t[['span','r','q','H','rms','near','sep','more','newdays']].head(6).round(3).to_string(index=False),flush=True)
        t.to_csv(w/'op-links.csv',index=False)
        ids=set(' '.join(t.ids+' '+t.extra).split())
        d[d.measurement_id.astype(str).isin(ids)].to_csv(w/'op-sources.csv',index=False)
    record=dict(tile=i,seeds=len(h),quadruples=len(links),accepted=len(t))
    print('reviewed',record,flush=True)
    (w/'op-done.json').write_text(json.dumps(record))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    p.add_argument('--start',type=int,default=27)
    a=p.parse_args()
    f=compile_pass()
    stop=time.monotonic()+a.minutes*60
    seen=set()
    while True:
        for i in range(a.start,len(list(centers()))):
            w=stream/f'{i:03d}'
            if i in seen or (w/'op-done.json').exists() or not (w/'sample.json').exists():continue
            if (ROOT/'halt').exists() or (stream/'stop').exists():raise SystemExit
            seen.add(i)
            try:run(i,f)
            except ValueError as e:print('failed',i,str(e)[:115],flush=True)
        if time.monotonic()>=stop:break
        time.sleep(36)
