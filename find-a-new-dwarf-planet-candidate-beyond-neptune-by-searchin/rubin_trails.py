"""Measure a night's trail around each slow-orbit detection across source IDs."""
from rubin_audit import *
from pathlib import Path


def project(g,ref):
    return (vec(g.ra,g.dec)@basis(vec(ref.ra,ref.dec))[:2].T)*AS


def trace(q,row):
    # Hypothesize a constant velocity joining two separated times, then
    # refit all nearby exposures, including sources assigned other IDs.
    t=24*(q.utc.values-row.utc)
    x=project(q,row)
    ks=np.flatnonzero((abs(t)>.09)&(abs(t)<2.1))
    if not len(ks):return
    vel=x[ks]/t[ks,None]
    vel=vel[(norm(vel)>7.)&(norm(vel)<100.)]
    best=0
    result=None
    for v in vel:
        err=norm(x-t[:,None]*v)
        good=err<.47
        if good.sum()<4:continue
        for radius in (.43,.35,.33):
            order=np.argsort(err)
            ids=order[good[order]]
            ids=ids[~q.visit.iloc[ids].duplicated()]
            if len(ids)<4:break
            coeff=np.linalg.lstsq(np.column_stack([np.ones(len(ids)),t[ids]]),x[ids],rcond=None)[0]
            err=norm(x-coeff[0]-t[:,None]*coeff[1])
            good=err<radius
        if len(ids)<4 or len(ids)<=best or norm(coeff[0])>.30:continue
        speed=norm(coeff[1])
        span=np.ptp(t[ids])
        rms=np.sqrt(np.mean(err[ids]**2))
        if speed<8 or span*speed<2.0 or rms>.23:continue
        best=len(ids)
        result=dict(speed=speed,ntrail=best,trailRMS=rms,hours=span,travel=speed*span,
                   associations=q.oid.iloc[ids].nunique(),anchor=int(row.measurement_id),
                   trail=' '.join(q.measurement_id.iloc[np.sort(ids)].astype(str)))
    return result


def scan(i,a,t):
    result=[]
    v=vec(a.ra,a.dec)
    tree=cKDTree(v)
    for p in t.itertuples():
        if p.fast or p.fixed or p.sep<10:continue
        g=a[a.measurement_id.astype(str).isin(p.ids.split())]
        for day,b in g.groupby(g.utc.astype(int)):
            best=None
            # Use up to five anchors per day, reattaching the best trail.
            for r in b.iloc[np.unique(np.linspace(0,len(b)-1,min(5,len(b))).astype(int))].itertuples():
                ids=tree.query_ball_point(vec(r.ra,r.dec),120/AS)
                q=a.iloc[ids]
                z=q[(abs(q.utc-r.utc)<.093)&(abs(q.V-r.V)<1.4)&(~q.isnegative)&(~q.isdipole)]
                item=trace(z.sort_values('utc'),r)
                if item and (not best or item['ntrail']>best['ntrail']):best=item
            if best:result.append(dict(tile=i,case=p.case,day=day,**best))
    return pd.DataFrame(result)


def run(i):
    w=stream/f'{i:03d}'
    a=raw(i)
    t=pd.read_csv(w/'audit.csv')
    f=scan(i,a,t)
    if len(f):
        f.to_csv(w/'trails.csv',index=False)
        print(i,f[['case','day','speed','ntrail','associations','trailRMS','travel']].round(3).to_string(index=False),flush=True)
    y=t[~(t.fast.astype(bool)|t.fixed.astype(bool))&(t.sep>=10)]
    if len(f):y=y[~y.case.isin(f.case)]
    if len(y):
        print('remaining',i,y[['case','r','H','V','span','lo','hi','n','rms','typical','near','sep']].round(3).head(8).to_string(index=False),flush=True)
    (w/'trail.json').write_text(json.dumps(dict(cases=int(f.case.nunique()) if len(f) else 0,left=len(y))))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    a=p.parse_args()
    end=time.monotonic()+a.minutes*60
    while True:
        for i,c in enumerate(centers()):
            w=stream/f'{i:03d}'
            if (w/'trail.json').exists() or not (w/'audit.csv').exists():continue
            if (ROOT/'halt').exists() or (stream/'stop').exists():raise SystemExit
            run(i)
        if time.monotonic()>=end:break
        time.sleep(30)
