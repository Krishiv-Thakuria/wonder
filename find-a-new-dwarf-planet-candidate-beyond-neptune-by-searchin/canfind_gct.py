"""Compare the CANFind 2014/2017 recovery and ensuing prediction with the GCT0263 listing."""
from canfind_third import *
from conventions import compare,fetch
from pathlib import Path
import shutil,tempfile
p=Path('measurements')/'canfind-263'
def freeze():
    p.mkdir(exist_ok=True)
    for name in ['visits.csv','motion.csv','family.csv','second/hits.csv','second/measure.csv.gz','third/itf.csv','third/plan.csv','third/objects-0.csv.gz','third/objects-20.csv.gz','third/measure.csv.gz']:
        (p/name).parent.mkdir(exist_ok=True)
        shutil.copyfile(base/name,p/name)
    for k in [57474,57865,57486,57845,57160,56419,57812]:
        name=f'other-{k}.csv.gz'
        shutil.copyfile(base/name,p/name)
    a=pd.read_csv(base/'links.csv')
    d=prepare(p)
    a=a[a.id.isin(d.id)]
    a.to_csv(p/'links.csv',index=False)
    e=all_visits()
    ids=set()
    for name in ['motion.csv','second/measure.csv.gz','third/measure.csv.gz','third/plan.csv']:
        ids.update(pd.read_csv(p/name).exposure)
    e[e.exposure.isin(ids)].to_csv(p/'camera.csv',index=False)
    q=pd.read_csv(fetch('catalog.csv'))
    q[q.id=='GCT0263'].to_csv(p/'comparison.csv',index=False)
def search_check(full=False):
    with tempfile.TemporaryDirectory() as tmp:
        w=Path(tmp)
        for name in ['visits.csv','motion.csv','family.csv']:
            shutil.copyfile(p/name,w/name)
        for file in p.glob('other-*.csv.gz'):shutil.copyfile(file,w/file.name)
        if not full:shutil.copyfile(p/'links.csv',w/'links.csv')
        link(w)
        d=prepare(w)
        a=pd.read_csv(w/'links.csv')
        good=a[(a.e<1)&(a.p>.003)&(a.q>10)].reset_index(drop=True)
        ep=tdb(pd.read_csv(w/'motion.csv').mjd.to_numpy()).mean()
        o=observer(d.mid.to_numpy(),'W84')
        t=tdb(d.mid.to_numpy())
        v=vec(d.ra,d.dec)
        hits=[]
        for k in range(0,len(good),76):
            b=good.iloc[k:k+76]
            u=predict(b[statecols].to_numpy(),t-ep,o)[0]
            sep=AS*norm(u-v)
            gap=abs(b.mjd.to_numpy()[:,None]-d.mid.to_numpy())
            for i,j in zip(*np.where((gap>.45)&(sep<1.))):
                hits.append((b.id.iloc[i],d.id.iloc[j]))
        print('associations within 1 arcsec',len(hits),'sets of IDs',len(set(sum([list(z) for z in hits],[]))))
        keys=set(pd.read_csv(p/'second'/'hits.csv').id)
        assert set(sum([list(z) for z in hits],[]))==keys
def verify():
    ex=pd.read_csv(p/'camera.csv')
    f,d=combine(p,ex)
    w=p/'third'
    t=pd.read_csv(w/'plan.csv')
    expected=forecasts(f,d,ex)
    assert set(t.expnum)==set(expected.expnum)
    r=timed(pd.read_csv(w/'measure.csv.gz'),ex)
    pos,cov,_=f.predict(r.mjd.to_numpy(),'W84')
    err=AS*norm(vec(r.ra,r.dec)-vec(*pos.T))
    print('third season',len(t),'exposures',t.night.nunique(),'nights','residual',err,'sigma',np.sqrt(np.linalg.eigvalsh(cov)[:,1]))
    print(r[['measid','mjd','ra','dec','mag_auto','filter','flags']].to_string(index=False))
    assert len(err)==1 and err[0]<.3
    y=pd.concat([d,r],ignore_index=True).sort_values('mjd')
    assert y.measid.is_unique
    epoch=float(np.floor(y.mjd.max()))
    g=Fit(y.mjd,'W84',y.ra,y.dec,y.sig,epoch=epoch)
    g.solve(f.g.integrate(f.state,f.epoch,f.epoch-1,epoch+1)([epoch])[0])
    cat=pd.read_csv(p/'comparison.csv').set_index('id')
    print('all',len(y),'nights',y.mjd.astype(int).nunique(),'days',np.ptp(y.mjd.to_numpy()),'rms',g.rms,'max',max(norm(g.res)))
    print('elements',elements(g.state))
    print('prior listing',cat.to_string())
    print('diff',compare('GCT0263',g.state,epoch,cat))
    u,_,rho=g.evaluate(g.state,g.t,g.obs)
    H=y.V.to_numpy()-5*np.log10(rho*norm(g.obs+u*rho[:,None]))
    print('approx H',np.percentile(H,[10,50,90]))
    return g,y
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--freeze',action='store_true')
    arg.add_argument('--full',action='store_true')
    arg.add_argument('--fit-only',action='store_true')
    a=arg.parse_args()
    if a.freeze:freeze()
    verify()
    if not a.fit_only:search_check(a.full)
