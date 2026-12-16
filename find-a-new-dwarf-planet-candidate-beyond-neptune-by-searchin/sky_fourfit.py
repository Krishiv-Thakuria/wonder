"""Audit the mixed four-season search at the original image times for both surveys."""
from sky_jointfour import *
from sky_driftfit import measure
from scipy.stats import chi2
p=Path('measurements/mixed-four')
def export(d=p):
    d.mkdir(exist_ok=True)
    stats=[]
    for path in sorted(folder.glob('*/stats.json')):
        k=json.loads(path.read_text())
        counts=k.pop('counts')
        stats.append(dict(tile=int(path.parent.name),**k,**{'count'+str(j):v for j,v in enumerate(counts)}))
    pd.DataFrame(stats).to_csv(d/'stats.csv',index=False)
    for name in ['hits','gravity','raw','seeds']:
        q='raw*.csv' if name=='raw' else '*/'+name+('.csv.gz' if name=='seeds' else '.csv')
        x=pd.concat([pd.read_csv(f) for f in sorted(folder.glob(q))],ignore_index=True)
        if name=='seeds':x=x.drop_duplicates('id').drop(columns=['idx'])
        x.to_csv(d/(name+'.csv.gz'),index=False)
    for name in ['verified.csv','associations.csv.gz']:
        pd.read_csv(folder/name).to_csv(d/name,index=False)

def measured(d):
    raw=pd.read_csv(d/'raw.csv.gz')
    x=measure(raw)
    x=x.assign(id='SM'+x.object_id.astype(str),code=site,sigma=np.hypot(x.sig,.09),exposure=x.image_id.astype(str))
    z=pd.read_csv(d/'associations.csv.gz')
    z=z.assign(id=z.oid,code='I41',sigma=.26,V=z.magpsf+z.fid.map({1:-.43,2:.32,3:.55}),
               exposure=z.candid.astype(str))
    use=['id','code','mjd','ra','dec','V','sigma','exposure']
    return pd.concat([x[use],z[use]],ignore_index=True)

def replay(d=p,save=False,selected=False):
    y=measured(d)
    g=pd.read_csv(d/'gravity.csv.gz')
    b=pd.read_csv(d/'verified.csv')
    hits=pd.read_csv(d/'hits.csv.gz')
    stats=pd.read_csv(d/'stats.csv')
    print('fields',len(stats),'counts',stats.sum(numeric_only=True).to_dict())
    print('fits',len(g),'held-out dates',int(g.trials.sum()),'under 2.5 arcsec',
          int((hits.control==0).sum()),'8 shifted controls',int((hits.control!=0).sum()))
    prior=b[(b.rms<.34)&(b.maxerr<.73)&(b.q>10)&(b.e<1)]
    checks=set(zip(prior.tile,prior.row))
    ids=set(' '.join(g.ids).split())
    print('requested',len(ids),'usable',len(ids&set(y.id)),'individual',len(y))
    rows=[]
    for r in g.itertuples(index=False):
        eligible=(r.tile,r.row) in checks
        if selected and not eligible:continue
        if stop():return
        x=y[y.id.isin(r.ids.split())].sort_values('mjd')
        tag=dict(tile=r.tile,row=r.row,ids=r.ids,earlier=eligible,n=len(x),groups=x.id.nunique())
        rows.append(tag)
        if x.id.nunique()!=4:tag['status']='incomplete';continue
        if x.duplicated(['mjd','code']).any() or x.duplicated(['exposure','code']).any():
            tag['status']='duplicate';continue
        try:
            f=Fit(x.mjd,x.code.to_numpy(),x.ra,x.dec,x.sigma,epoch=r.epoch).solve(
                    np.array([getattr(r,k) for k in statecols]))
        except (ValueError,np.linalg.LinAlgError):
            tag['status']='failed';continue
        el=elements(f.state)
        dof=2*len(x)-6
        H=x.V.median()-5*np.log10(el['r']*norm(f.state[:3]-f.obs).mean())
        tag.update(status='solved',rms=f.rms,worst=max(norm(f.res)),p=chi2.sf(f.chi2,dof),
                   chi=f.chi2,df=dof,span=np.ptp(x.mjd),spread=np.ptp(x.V),H=H,epoch=f.epoch,
                   **el,**dict(zip(statecols,f.state)))
    z=pd.DataFrame(rows)
    print('complete',z.status.value_counts().to_dict(),flush=True)
    if save:z.to_csv(d/'individual.csv',index=False)
    ok=z[(z.e<1)&(z.q>10)&(z.rms<.34)&(z.worst<.73)&(z.spread<1.5)]
    print('all-exposure screen',len(ok))
    print(z[z.earlier|z.index.isin(ok.index)][['tile','row','earlier','n','status','rms','p','q','e','r','spread','H']].round(4).head(25).to_string(index=False))
    return z,y
if __name__=='__main__':
    import sys
    if '--export' in sys.argv:export()
    replay(save='--export' in sys.argv,selected='--selected' in sys.argv)
