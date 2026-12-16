"""Check predicted fourth nights with each contributing DECam position."""
from decam_hybridlink import *
from decam_colortest import timed
from decam_colorid import measure
from sky import elements
from ztf_extra import cols,offsets
from orbit import Fit,Gravity
from scipy.stats import chi2
from decam_colorcheck import screen
from known import Catalog
from itertools import combinations
def review(group='ab',limit=.81):
    z=[];stats=[];rows=[]
    for f in sorted(workspace.glob('*/stats.json')):
        w=f.parent
        if w.name[0] not in group:continue
        d=json.loads(f.read_text())
        if not d:continue
        stats.append(d)
        if not (w/'hits.csv.gz').exists():continue
        x=pd.read_csv(w/'hits.csv.gz')
        a=pd.read_csv(w/'solutions.csv.gz')
        if not len(x):continue
        u=x.join(a,on='trial')
        v=u[(u.sep<limit)&(abs(u.dV)<1.)]
        rows.append(v.assign(patch=w.name))
        z.extend(pd.read_csv(w/(name+'.csv.gz'))[['id','ndet','ra','dec','mjd','V']] for name in ['masters','objects'])
    print('coverage',len(stats),'anchors',sum(s['anchors'] for s in stats),'singletons',sum(s['singles'] for s in stats),'profiled',sum(s['counts'][4] for s in stats),'bound',sum(s['fits'] for s in stats),'screen',sum(s['luminous'] for s in stats),flush=True)
    if not rows:return
    b=pd.concat(rows,ignore_index=True)
    print('counts',b.groupby('control').size().reindex(range(9),fill_value=0).tolist())
    t=b[b.control==0].sort_values('sep').copy()
    t['all']=t.apply(lambda r:' '.join(sorted(set(r.ids.split()+[r.id]))),axis=1)
    t=t.drop_duplicates('all').reset_index(drop=True)
    names=' '.join(t['all']).split()
    m=pd.concat(z).drop_duplicates('id').set_index('id').loc[list(dict.fromkeys(names))].reset_index()
    print('distinct',len(t),'sources',len(m),'measurements',m.ndet.sum(),flush=True)
    return t,m

def freeze(w,group='ab',limit=.81):
    w.mkdir(exist_ok=True,parents=True)
    a,m=review(group,limit)
    a.to_csv(w/'input.csv',index=False)
    m.to_csv(w/'sources.csv',index=False)
    assert len(m)<160
    if (ROOT/'halt').exists():return
    b=measure(m,w)
    assert b is not None
    e=all_visits()
    e=e[e.exposure.isin(b.exposure)]
    e.to_csv(w/'visits.csv',index=False)
    assert set(b.exposure)==set(e.exposure)

def refit(w):
    y=timed(pd.read_csv(w/'measure.csv.gz'),pd.read_csv(w/'visits.csv'))
    a=pd.read_csv(w/'input.csv')
    b=pd.read_csv(w/'sources.csv')
    assert y.measid.is_unique
    assert set(b.id)==set(y.objectid)
    k=screen(y,set(y.objectid),Catalog())
    k.to_csv(w/'known.csv',index=False)
    k=k[k.worst<1.5].set_index('id')
    print('catalog',len(k),k.name.value_counts().to_dict())
    g=Gravity(55000,61500)
    fits=[]
    for j,r in a.iterrows():
        x=y[y.objectid.isin(r['all'].split())]
        if not x.expnum.is_unique:continue
        known='|'.join(sorted(set(k.name[u] for u in x.objectid if u in k.index)))
        f=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=r.epoch)
        f.g=g
        try:f.solve(r[cols].to_numpy(float))
        except (ValueError,ArithmeticError,np.linalg.LinAlgError):continue
        el=elements(f.state)
        r0=el['r']
        row=dict(index=j,patch=r.patch,master=r.master,known=known,n=len(x),nights=(x.mjd-.6).astype(int).nunique(),span=np.ptp(x.mjd.to_numpy()),
          chi=f.chi2,rms=f.rms,high=max(norm(f.res)),p=chi2.sf(f.chi2,2*len(x)-6),**el,
          H=x.V.median()-5*np.log10(r0*norm(f.state[:3]-f.obs).mean()),spread=np.ptp(x.V.to_numpy()),epoch=f.epoch,**dict(zip(cols,f.state)))
        fits.append(row)
    d=pd.DataFrame(fits)
    d.to_csv(w/'checked.csv',index=False)
    v=d[(d.e<1)&(d.q>10)&(d.p>.01)&(d.high<.69)&(d.nights>=4)]
    print('converged',len(d),'bound',sum(d.e<1),'pass',len(v),flush=True)
    print(d[d.e<1].nlargest(9,'p')[['index','patch','master','n','known','r','q','inc','H','p','spread','high']].round(3).to_string(index=False))
    return d
if __name__=='__main__':
    w=workspace/'audit'
    if not (w/'visits.csv').exists():freeze(w)
    refit(w)
