"""Frozen SDSS image search, sensitivity measurements and data retrieval."""
from stripe_flux import *
import shutil

dest=Path('measurements')
w=out/'025'
prefix='sloan25-'
keys=['frames-0','sources','pairs','photometry','shift-flux']


def load(key):
    return pd.read_csv(dest/(prefix+key+'.csv'))


def freeze():
    for key in keys:shutil.copyfile(w/(key+'.csv'),dest/(prefix+key+'.csv'))
    obs=pd.read_csv(w/'photometry.csv')
    y=obs[obs.initial==0]
    inject=np.load(w/'injections.npy')
    z=pd.DataFrame({'trial':np.arange(inject.shape[-1])})
    for k,r in enumerate(y.itertuples()):
        for j,name in enumerate(('raw','added')):
            z[str(r.run)+r.band+name]=inject[k,j]
    z.to_csv(dest/(prefix+'plants.csv'),index=False)
    q=pd.read_csv(w/'state-flux.csv.gz')
    # Compact per-state statistics and all bands for the top 25 states.
    q.nlargest(25,'value').to_csv(dest/(prefix+'top.csv'),index=False)
    q[['index','r','days','support','value']].round(6).to_csv(dest/(prefix+'grid.csv.gz'),index=False)


def replay():
    obs=load('photometry')
    raw=load('sources')
    print('detections',obs[obs.initial==1][['run','band','signal']].round(3).to_string(index=False))
    z=pd.read_csv(dest/(prefix+'grid.csv.gz'))
    a,s=grid(raw.sort_values('mjd'))
    np.testing.assert_allclose(norm(s[:,:3]),z.r,atol=.00001)
    n=load('shift-flux')
    real=z.value.max()
    print('best',real,'over',len(z),'best days',z.support.max(),'controls as high',sum(n.high.iloc[1:]>=real),'out of',len(n)-1)
    print('coverage distribution',z.days.value_counts().to_dict())
    assert abs(real-n.high.iloc[0])<.00001
    v=load('plants')
    ph=obs[obs.initial==0]
    for name in ['raw','added']:
        total=[]
        for run,q in ph.groupby('run'):
            signal=v[[str(run)+b+name for b in q.band]].values
            y=np.nansum(signal.clip(-5,5),axis=1)/np.sqrt(np.isfinite(signal).sum(1).clip(1))
            total.append(y.clip(-5,5))
        count=np.sum(np.asarray(total)>3,axis=0)
        print(name,'2+ dates',sum(count>=2),'3+ dates',sum(count>=3),'4 dates',sum(count==4),'out of',len(count))
    r=ph[ph.band=='r']
    print('r positives/negative controls',int(r.recovered.sum()),int(r.false.sum()),'out of',int(r.injections.sum()))


def acquire():
    w.mkdir(exist_ok=True,parents=True)
    for key in keys[:3]:shutil.copyfile(dest/(prefix+key+'.csv'),w/(key+'.csv'))
    q=load('photometry')
    selected=[str(r.run)+r.band for r in q.itertuples()]
    run(25,0,True,selected)
    got=pd.read_csv(w/'photometry.csv')
    if set(got.sha256)!=set(q.sha256):raise ValueError('missing or changed FITS image')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--images',action='store_true')
    cli=p.parse_args()
    if cli.images:acquire()
    if cli.freeze:freeze()
    replay()
