"""Compact replay of the motion-anchor survey with its control and two extra dates."""
from decam_hybridcase import *
from decam_angularmodels import proximity
from proximity import state
import tempfile,shutil
from contextlib import redirect_stdout
from pathlib import Path
import io
dest=Path('measurements/hybrid-motion')
def freeze():
    dest.mkdir(exist_ok=True)
    w=workspace/'audit'
    for name in ['input.csv','sources.csv','measure.csv.gz','visits.csv','checked.csv','dr10.csv','unused.csv.gz','quality.csv']:
        shutil.copyfile(w/name,dest/name)
    p=w/'case-31'
    for name in ['positions.csv','visits.csv','plan.csv']:
        shutil.copyfile(p/name,dest/('case-'+name))
    for f in p.glob('constrained-*.csv.gz'):shutil.copyfile(f,dest/f.name)
    hits=[];counts=[]
    for file in sorted(workspace.glob('[ab]*/stats.json')):
        stats=json.loads(file.read_text())
        if not stats:continue
        counts.append(stats)
        f=file.parent/'hits.csv.gz'
        if not f.exists():continue
        v=pd.read_csv(f)
        if len(v):
            s=pd.read_csv(file.parent/'solutions.csv.gz')
            t=v.join(s[['ids']],on='trial').assign(patch=stats['key'])
            hits.append(t)
    pd.DataFrame(counts).to_csv(dest/'counts.csv',index=False)
    pd.concat(hits,ignore_index=True).to_csv(dest/'predictions.csv.gz',index=False)
    # Include the inputs for a complete native search of the positive-control field.
    a=pd.read_csv(workspace/'anchors.csv.gz')
    key,ra,dec,r,f=next(rec for rec in patches() if rec[0]=='a54')
    a=a[AS*norm(vec(a.ra,a.dec)-vec(ra,dec))<3600*(r+1.16)].copy()
    a.to_csv(dest/'rates.csv',index=False)
    shutil.copyfile(f,dest/'raw.csv.gz')
    m=pd.read_csv(f)
    ex=all_visits()
    # Retain adjacent times on both sides of every raw timestamp.
    q=np.searchsorted(ex.mjd.to_numpy(),m.mjd.to_numpy())
    ids=np.unique(np.clip(np.r_[q,q-1],0,len(ex)-1))
    ex.iloc[ids].to_csv(dest/'camera.csv.gz',index=False)
    pd.DataFrame([dict(ra=ra,dec=dec,r=r)]).to_csv(dest/'field.csv',index=False)
def control(p):
    import decam_hybridlink as link
    a=pd.read_csv(dest/'rates.csv')
    ex=pd.read_csv(dest/'camera.csv.gz')
    u=pd.read_csv(dest/'field.csv').iloc[0]
    org=link.workspace
    try:
        link.workspace=p
        fn=link.build()
        row=link.search(p,'a54',(u.ra,u.dec,u.r),dest/'raw.csv.gz',a,ex,fn,compile_prediction(p))
    finally:link.workspace=org
    assert row['counts'][-1]==23 and row['luminous']==6 and row['hits']==[6]+[0]*8
    s=timed(pd.read_csv(dest/'measure.csv.gz'),pd.read_csv(dest/'visits.csv'))
    a=pd.read_csv(dest/'input.csv')
    h=a[a.patch=='a54']
    assert len(h)==2
    x=s[s.objectid.isin(' '.join(h['all']).split())]
    c=Catalog()
    k=np.flatnonzero(np.char.find(c.name.astype(str),'2014 FU71')>=0).item()
    f=Fit(x.mjd,'W84',x.ra,x.dec,.2,epoch=c.t[k])
    v=f.evaluate(state(c,k),f.t,f.obs)[0]
    miss=norm(v-f.v)*AS
    print('known object',c.name[k],len(x),'positions','largest error',round(max(miss),5))
    assert max(miss)<1.5
def replay():
    d=pd.read_csv(dest/'counts.csv')
    print('regions',len(d),'anchors',d.anchors.sum(),'entries',d.singles.sum(),'profiles',sum(json.loads(c)[4] for c in d.counts),
          'fits',d.fits.sum(),'bright',d.luminous.sum())
    z=pd.read_csv(dest/'predictions.csv.gz')
    t=z[(z.sep<.81)&(abs(z.dV)<1.)]
    print('initial hits',t.groupby('control').size().reindex(range(9),fill_value=0).tolist())
    q=t[t.control==0]
    names={' '.join(sorted(set(r.ids.split()+[r.id]))) for r in q.itertuples()}
    assert names==set(pd.read_csv(dest/'input.csv')['all'])
    print('distinct',len(names))
    with tempfile.TemporaryDirectory() as td:
        p=Path(td)
        control(p)
        for name in ['input.csv','sources.csv','measure.csv.gz','visits.csv']:
            shutil.copyfile(dest/name,p/name)
        v=refit(p)
        np.testing.assert_allclose(v.rms,pd.read_csv(dest/'checked.csv').rms,atol=.0001)
    q=shortlist(v)
    qual=pd.read_csv(dest/'quality.csv')
    assert set(qual['index'])==set(q['index'])
    y=pd.read_csv(dest/'unused.csv.gz')
    report(qual,y)
    z=timed(pd.read_csv(dest/'case-positions.csv'),pd.read_csv(dest/'case-visits.csv'))
    extra=y[(y.trial==31)&(y.control==0)&(abs(y.dV)<1.1)&(y.sigma<3.6)&(y.sep<1.6)].id.to_list()
    assert len(extra)==2
    f,g=test(z,q.set_index('index').loc[31],extra)
    assert abs(g.rms-.2658)<.0001
    h=pd.read_csv(dest/'case-plan.csv')
    xy=f.predict(h.mid,'W84')[0]
    err=AS*norm(vec(*xy.T)-vec(h.pra,h.pdec))
    print('other predictions',len(h),'maximum change',max(err))
    assert max(err)<.04
    batches=[]
    for j in range(0,len(h),36):
        objects=pd.read_csv(dest/f'constrained-{j}.csv.gz')
        v=compare(h.iloc[j:j+36],objects)
        if len(v):batches.append(v)
    q=pd.concat(batches,ignore_index=True)
    print('time matched',len(q),'closest',q.err.min(),'within 2 sigma',sum(q.sig<2))
    assert q.err.min()>2.11 and len(q)==110
    b=proximity(pd.read_csv(dest/'sources.csv'),pd.read_csv(dest/'dr10.csv'))
    print('background coincidence',int(b.coincidence.sum()),'of',len(b))
if __name__=='__main__':
    import sys
    if '--freeze' in sys.argv:freeze()
    replay()
