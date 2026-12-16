"""Refit the most promising different-night predictions with planetary perturbations."""
from decam_angularbridge import *
from decam_angularsingle import all_visits,timed,measure
from orbit import Fit
def shortlist(q,limit=55):
    b=q.copy()
    b['key']=[tuple(sorted(x)) for x in b[['seed','other']].to_numpy()]
    b['score']=b.gap+.73*abs(b.V-b.V2)+.60*abs((b.V+b.V2)/2.-23.7)
    return b[(abs(b.dt)>290)&(b.gap<2.7)].sort_values('score').drop_duplicates('key').head(limit)
def capture(p,dest):
    t=shortlist(pd.read_csv(p/'repeats.csv'))
    if not len(t):return
    print('trials',len(t),flush=True)
    d=prepare(p)
    a=d[d.id.isin(set(t.seed)|set(t.other))]
    s=pd.read_csv(p/'bridge.csv.gz')
    dest.mkdir(exist_ok=True)
    t.drop(columns=['key']).to_csv(dest/'tests.csv',index=False)
    s[s.id.isin(t.seed)].to_csv(dest/'seed.csv',index=False)
    assert len(a)<144 and a.ndet.sum()<1800
    if (ROOT/'halt').exists():return
    measure(a,dest)
def assess(p,dest,ex):
    s=pd.read_csv(dest/'seed.csv').set_index('id')
    x=pd.read_csv(p/'motion.csv')
    f=pd.read_csv(p/'family.csv')
    m=pd.read_csv(dest/'measure.csv.gz')
    y=timed(m[m.exposure.isin(ex.exposure)],ex)
    z=ex.set_index('exposure')
    y['width']=y.fwhm/z.loc[y.exposure,'fwhm'].to_numpy()
    t=pd.read_csv(dest/'tests.csv')
    rows=[]
    for r in t.itertuples():
        if (ROOT/'halt').exists():return
        v=s.loc[r.seed,statecols].to_numpy(float)
        b=y[y.objectid.isin([r.seed,r.other])]
        if not b.expnum.is_unique or b.objectid.nunique()!=2:continue
        pos=pd.concat([x,b])
        g=Fit(pos.mjd,'W84',pos.ra,pos.dec,pos.sig,epoch=f.epoch.iloc[0],limits=(55000.,62000.))
        try:g.solve(v)
        except (ValueError,np.linalg.LinAlgError):continue
        e=elements(g.state)
        delta=norm(g.res[len(x):])
        rows.append(dict(seed=r.seed,other=r.other,n=len(pos),chi=g.chi2,rms=g.rms,gap=r.gap,err=delta.max(),
           width=b.width.between(.52,1.58).all(),dV=max(abs(b.V-x.V.median())),r=e['r'],q=e['q'],a=e['a'],e=e['e'],H=x.V.median()-10*np.log10(e['r']),
           **dict(zip(statecols,g.state))))
    if not len(rows):return
    a=pd.DataFrame(rows).sort_values('chi')
    ok=a[(a.e<1)&(a.err<.7)]
    print('all',len(a),'bound',sum(a.e<1),'ok',len(ok),'width',sum(ok.width),'acceptable V',sum(ok.width&(ok.dV<.7)),flush=True)
    print(a[a.e<1].iloc[:8,:14].round(4).to_string(index=False),flush=True)
    return a
def run(p,name='three'):
    w=p/name
    if not (w/'measure.csv.gz').exists():capture(p,w)
    if (w/'measure.csv.gz').exists():
        a=assess(p,w,all_visits())
        if a is not None:a.to_csv(w/'orbits.csv',index=False)
if __name__=='__main__':run(ROOT/'angular'/'single'/'stitch'/'119349_8474'/'long')
