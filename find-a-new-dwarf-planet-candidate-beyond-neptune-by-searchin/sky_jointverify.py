"""Check mixed orbits against the individual ZTF detections rather than nightly means."""
from sky_jointtest import *
from ztf_multi import sql,cache

def export(p):
    p.mkdir(exist_ok=True,parents=True)
    a=pd.concat([pd.read_csv(f) for f in sorted(base.glob('*/gravity.csv'))],ignore_index=True)
    v=pd.concat([pd.read_csv(f) for f in sorted(base.glob('*/seeds.csv.gz'))],ignore_index=True).drop_duplicates('id')
    a.to_csv(p/'fits.csv.gz',index=False)
    v.to_csv(p/'seeds.csv',index=False)
    h=pd.concat([pd.read_csv(f) for f in sorted(base.glob('*/hits.csv'))],ignore_index=True)
    h.to_csv(p/'hits.csv',index=False)
    ids=set(v[v.code=='I41'].id)
    y=[]
    for i in range(len(grid())):
        f=cache(sql(i))
        if not f.exists():continue
        x=pd.read_csv(f)
        x=x[x.oid.isin(ids)]
        if len(x):y.append(x)
    raw=pd.concat(y,ignore_index=True).drop_duplicates('candid')
    assert ids==set(raw.oid)
    raw.to_csv(p/'alerts.csv',index=False)
    stats=pd.DataFrame([dict(tile=int(f.parent.name),**json.loads(f.read_text())) for f in sorted(base.glob('*/stats.json'))])
    stats.to_csv(p/'search.csv',index=False)

def test(r,v,z):
    d=v.loc[r['ids'].split()]
    x=d[d.code==site].copy()
    y=z[z.oid.isin(d[d.code=='I41'].index)].copy().sort_values('mjd')
    y['V']=y.magpsf+y.fid.map({1:-.43,2:.32,3:.55})
    b=pd.concat([x.reset_index(),y.assign(code='I41')],ignore_index=True)
    sigma=np.where(b.code==site,.23,.26)
    f=Fit(b.mjd,b.code.to_numpy(),b.ra,b.dec,sigma,epoch=r.epoch)
    state=r[statecols].to_numpy(float)
    u=f.evaluate(state,f.t,f.obs)[0]
    dx=AS*(u-vec(b.ra,b.dec))
    j=len(x)
    # Remove any common offset per night to isolate the measured change.
    gaps=[]
    for oid in y.oid.unique():
        t=dx[j:][(y.oid==oid).to_numpy()]
        gaps.append(max(norm(t-t.mean(axis=0))))
    f.solve(state)
    e=elements(f.state)
    return dict(n=len(b),ztf=len(y),delta=max(gaps),back=max(norm(dx[j:])),dV=np.ptp(b.V.to_numpy()),
        pos=int(y.isdiffpos.min()),rms=f.rms,maxerr=max(norm(f.res)),chi=f.chi2,
        r=e['r'],e=e['e'],q=e['q'],H=b.V.median()-10*np.log10(e['r']))
def run(p=Path('measurements/mixed-south')):
    q=pd.read_csv(p/'search.csv')
    a=pd.read_csv(p/'fits.csv.gz')
    v=pd.read_csv(p/'seeds.csv').set_index('id')
    h=pd.read_csv(p/'hits.csv')
    z=pd.read_csv(p/'alerts.csv')
    print('regions',len(q),'pairs, joins and preselection',np.sum([json.loads(s) for s in q.counts],axis=0))
    print('states',len(a),'prediction visits',a.trials.sum(),'hits',h.groupby('control').size().reindex(range(9),fill_value=0).tolist())
    print('distinct surveys',v.code.value_counts().to_dict(),'individual alerts',len(z))
    out=[]
    for j,r in a.iterrows():
        try:d=test(r,v,z)
        except (ValueError,np.linalg.LinAlgError) as exc:
            print('exception',j,type(exc).__name__)
            continue
        out.append(dict(tile=r.tile,row=r.row,**d))
    t=pd.DataFrame(out)
    good=(t.e<1)&(t.q>10)&(t.rms<.36)&(t.maxerr<.8)
    print('full',len(t),'bound',sum(t.e<1),'distant consistent',sum(good),'also photometry',sum(good&(t.dV<1.35)&(t.pos>0)))
    print(t[good].nsmallest(8,'rms').round(3).to_string(index=False))
    print(t[(t.tile==50)&(t.row==5)].round(3).to_string(index=False))
    return t
if __name__=='__main__':run()
