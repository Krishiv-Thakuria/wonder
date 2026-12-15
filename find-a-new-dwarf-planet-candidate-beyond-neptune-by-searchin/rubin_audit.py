"""Look for sustained motion or an incompatible trajectory in the full source history."""
from rubin_consensus import *
from rubin_link import predict
from sky import unit,basis


def slopes(q):
    t=q.utc.values
    h=(t-t.mean())*24.
    if np.ptp(h)<.01 or len(np.unique(h))<3:return 0.,0.,np.inf
    u=vec(q.ra,q.dec)
    xy=u@basis(unit(u.mean(axis=0)))[:2].T*AS
    xy-=xy.mean(axis=0)
    rate=h@xy/(h@h)
    residual=np.sqrt(np.mean(norm(xy-h[:,None]*rate)**2))
    return norm(rate),norm(rate)*np.ptp(h),residual


def geometry(a):
    utc,which=np.unique(a.utc.values,return_inverse=True)
    return tdb(utc),observer(utc,'X05'),vec(a.ra,a.dec),which


def analyze(rawdata,p,cache=None):
    a=rawdata
    t,o,v,which=geometry(a) if cache is None else cache
    pred=predict(p[cols].values.astype(float)[None],t-p.epoch,o)[0][0][which]
    sep=AS*norm(v-pred)
    target=a.measurement_id.astype(str).isin(p.ids.split())
    g=a[target]
    assert len(g)==p.n
    near=a[(sep<.7)&(~target)&(abs(a.V-p.V)<1.25)]
    yes=near[~near.utc.astype(int).isin(g.utc.astype(int))]
    total=[]
    for k,v in g.groupby(['oid',g.utc.astype(int)]):
        q=a[a.oid==k[0]]
        same=q[q.utc.astype(int)==k[1]]
        v0,travel,rms=slopes(same)
        fixed=False
        f=q[q.utc.astype(int)!=k[1]]
        if len(f):
            fixed=bool(np.min(AS*norm(vec(f.ra,f.dec)-unit(vec(v.ra,v.dec).mean(axis=0))))<1.0)
        total.append(dict(oid=str(k[0]),day=k[1],n=len(v),all=len(same),time=np.ptp(same.utc)*24,
            speed=v0,length=travel,rms=rms,fast=v0>8 and travel>1.1 and rms<.32,fixed=fixed,
            template=float(np.nanmedian(abs(v.templateflux/v.psfflux))),reliability=v.reliability.median()))
    b=pd.DataFrame(total)
    summary=dict(fast=int(b.fast.sum()),fixed=int(b.fixed.sum()),bright_template=int(sum(b.template>5)),
        distinct_extra=len(near),other_dates=yes.utc.astype(int).nunique(),extra=' '.join(yes.measurement_id.astype(str)),
        groups=len(b),typical=float(g.reliability.median()),real_min=float(g.reliability.min()),
        peak_rate=float(b[b.fast].speed.max()) if b.fast.any() else 0.)
    return summary,b


def check(i):
    w=stream/f'{i:03d}'
    t=pd.read_csv(w/'fits.csv')
    d=raw(i)
    cache=geometry(d)
    items=[]
    table=[]
    for k,p in t.iterrows():
        v,q=analyze(d,p,cache)
        items.append(dict(tile=i,case=k,**v))
        table.append(q.assign(case=k))
    u=pd.concat([t,pd.DataFrame(items)],axis=1)
    q=pd.concat(table,ignore_index=True)
    q.to_csv(w/'motions.csv',index=False)
    u.to_csv(w/'audit.csv',index=False)
    print('checked',i,len(u),'fast',sum(u.fast>0),'stationary',sum(u.fixed>0),'priority',flush=True)
    s=u[(u.fast==0)&(u.fixed==0)&(u.sep>10)&((u.H<6.5)|(u.other_dates>0)|(u.n>=11))]
    if len(s):print(s[['case','n','days','span','r','H','rms','typical','bright_template','other_dates','distinct_extra']].round(3).to_string(index=False)[:950],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    a=p.parse_args()
    end=time.monotonic()+60*a.minutes
    while True:
        for i,c in enumerate(centers()):
            w=stream/f'{i:03d}'
            if (w/'audit.csv').exists() or not (w/'fits.csv').exists() or not (w/'consensus.json').exists():continue
            if (ROOT/'halt').exists() or (stream/'stop').exists():raise SystemExit
            check(i)
        if time.monotonic()>=end:break
        time.sleep(36)
