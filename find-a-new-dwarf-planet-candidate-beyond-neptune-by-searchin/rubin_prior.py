"""Check our 2025 object recoveries against Cerati (2026), arXiv:2611.38833."""
from rubin_retrace import *
from rubin_span import offsets
from astropy.time import Time
from pathlib import Path
from io import BytesIO
import requests,tarfile,hashlib

url='https://arxiv.org/src/2611.38833'
tables={'archival_positions':'05379fbe8f869b617bd40ef231b9ffb55562f1d84e242dd83d595941419788d2',
        'rubin_alert_associations':'aef22ed1d845270eed0e10bb75d8b02a6230903729dee9e1dfe45d0cded134c8'}

def sources():
    home.mkdir(exist_ok=True,parents=True)
    paths={k:home/f'cerati-{k}.csv' for k in tables}
    if not all(p.exists() for p in paths.values()):
        res=requests.get(url,timeout=90)
        res.raise_for_status()
        with tarfile.open(fileobj=BytesIO(res.content),mode='r:*') as archive:
            for k,p in paths.items():
                data=archive.extractfile(f'anc/{k}.csv').read()
                assert hashlib.sha256(data).hexdigest()==tables[k]
                p.write_bytes(data)
    for k,p in paths.items():assert hashlib.sha256(p.read_bytes()).hexdigest()==tables[k]
    return [pd.read_csv(p,comment='#') for p in paths.values()]

def compare(log=True):
    w,a=sources()
    results=[]
    for i,k in groups+known:
        earlier,new,b=load(i,k,'',False)
        tag=b['name']
        ext=a[a.designation==tag]
        match=new.measurement_id.isin(ext.diaSourceId)
        old=w[w.designation==tag]
        results.append(dict(name=tag,n=len(new),nights=new.utc.astype(int).nunique(),overlap=sum(match),
                absent=sum(~match),absent_nights=new[~match].utc.astype(int).nunique(),priorW84=len(old)))
    d=pd.DataFrame(results)
    if log:
        print(d.to_string(index=False))
        print(d.select_dtypes('number').sum().to_dict(),flush=True)
    return d

def reference(label):
    w,a=sources()
    b=w[w.designation==label].copy()
    b['mid']=Time(b.obsTime.values.tolist(),scale='utc').mjd
    return b,a[a.designation==label].copy()

def report(label='2025 NK190',freeze=False):
    tag=label.split()[-1]
    prior,alerts=reference(label)
    old,fit=baseline(label)
    print('initial',len(old),'d',np.ptp(old['mjd']),'rms',fit.rms,flush=True)
    if freeze:
        d=cached(label)
        d.to_csv(saved/f'{tag}-cones.csv',index=False)
    d=pd.read_csv(saved/f'{tag}-cones.csv')
    # Fit the previous publication's early positions only with the
    # original MPC discovery arc. Exclude all subsequent Rubin alerts.
    raw,follow,b=next((u for u in (load(i,k,'',False) for i,k in groups+known) if u[2]['name']==label))
    p=to_obs(raw)
    r=ground(prior)
    mpc=solve(p,b[cols].values.astype(float),b.epoch)
    train=solve(np.r_[p,r],mpc.state,mpc.epoch)
    print('reference',len(p),len(r),train.rms,'max error',norm(train.res).max(),flush=True)
    use=follow[~follow.measurement_id.isin(alerts.diaSourceId)]
    print('other Rubin',len(use),'miss',offsets(train,to_obs(use))[0].round(3),flush=True)
    # Reconstruct our selection without using the supplementary catalog.
    n,l,worst,j,g,y=predict(label,d)[0]
    q=y.copy()
    q['reference_miss'],q['sig_ref']=offsets(train,ground(y))
    q['shared']=q.exposure.apply(lambda s:any(s.startswith(x) for x in prior.exposure))
    assert (q.shared.to_numpy()==(np.min(abs(q.mid.to_numpy()[:,None]-prior.mid.to_numpy())*86400,axis=1)<3.)).all()
    q['other_night']=~q.mid.astype(int).isin(prior.mid.astype(int))
    print(q[['expnum','mid','filter','held','reference_miss','shared','other_night']].round(4).to_string(index=False),flush=True)
    print('additional measurements',sum(~q.shared),'new nights',q[q.other_night].mid.astype(int).nunique(),
          'worst',q[~q.shared].reference_miss.max(),flush=True)
    # Combine our astrometry only. No double counting of repeated exposures.
    obs=np.r_[old,ground(q)]
    years=np.array([u.year for u in Time(obs['mjd'],format='mjd').datetime])
    print('joint',len(obs),'start',min(obs['mjd']),'end',max(obs['mjd']),'days',np.ptp(obs['mjd']),'rms',g.rms,'max',norm(g.res).max())
    print('state',g.epoch,g.state,'orbit',elements(g.state))
    vals=[]
    for yr in sorted(set(years)):
        test=years==yr
        f=solve(obs[~test],g.state,g.epoch)
        err,sig=offsets(f,obs[test])
        print('omit',yr,sum(test),'max',err.max(),'rms',np.mean(err**2)**.5,'sigma',max(sig))
        vals.append(pd.DataFrame(dict(mjd=obs['mjd'][test],site=np.char.decode(obs['code'][test]),ra=obs['ra'][test],
             dec=obs['dec'][test],year=yr,residual=norm(g.res)[test],miss=err,sigma=sig)))
    years=pd.concat(vals,ignore_index=True)
    if freeze:
        q.to_csv(saved/f'{tag}-matches.csv',index=False)
        years.to_csv(saved/f'{tag}-years.csv',index=False)
        pd.DataFrame([dict(name=label,epoch=g.epoch,**dict(zip(cols,g.state)))]).to_csv(saved/f'{tag}-state.csv',index=False)
        pd.DataFrame(g.cov,columns=cols).to_csv(saved/f'{tag}-cov.csv',index=False)
    else:
        check=pd.read_csv(saved/f'{tag}-matches.csv')
        assert q.measid.tolist()==check.measid.tolist()
        assert np.allclose(q.reference_miss,check.reference_miss,atol=.001)
        assert np.allclose(years.miss,pd.read_csv(saved/f'{tag}-years.csv').miss,atol=.001)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--only',action='store_true')
    p.add_argument('--name',default='2025 NK190')
    a=p.parse_args()
    compare()
    if not a.only:report(a.name,a.freeze)
