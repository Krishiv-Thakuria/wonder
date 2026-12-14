"""Exact sensitivity of the verified links to losing whole visits.

Keep the archive and the subset of known pure seeds fixed. Eliminating an
entire named visit can remove a seed or a remote test. Refit every nonempty
combination of the remote visits, then evaluate all visit masks.
"""
import os,sys,subprocess
import numpy as np
import pandas as pd
from astropy.time import Time
from sky import DATA,rows,elements
from fourth import load_seeds
from refit import makefit
from verify_visits import residual
from bridge import keys
from real_test import names

def analyze(name,case,orig,seeds,hits,out):
    a=orig[(orig['line']>=100000000+1000*case)&(orig['line']<100001000+1000*case)]
    a=a[np.argsort(a['mjd'])]
    labels=np.char.strip(a['name']).astype(str)
    visits=list(dict.fromkeys(labels))
    n=len(visits)
    if n>22:raise ValueError('Too many visits for exact enumeration')
    idx={q:k for k,q in enumerate(visits)}
    # Bit k denotes the presence of the kth visit.
    mask=lambda vv:sum(1<<idx[q] for q in set(vv))
    all_masks=np.arange(1<<n)
    passing=np.zeros_like(all_masks)
    passing2=np.zeros_like(all_masks)
    seeding=np.zeros_like(all_masks)
    fits=[]
    for r in out[out.decoded==name].itertuples():
        assert r.n_extra==0 and r.max90==0
        key=r.labels.split()
        want=mask(key)
        keep=(all_masks&want)==want
        seeding+=keep
        seed=seeds.loc[r.seed]
        train=a[np.isin(labels,key)]
        fit=makefit(train,seed.epoch,seed[keys].values.astype(float))
        held=orig[hits[hits.seed==r.seed].row.values]
        lab=np.char.strip(held['name']).astype(str)
        remote=list(dict.fromkeys(lab))
        assert len(remote)==len(set(r.other.split())) and len(held)==r.n_test
        assert not set(key)&set(remote)
        assert not set(a['line'][np.isin(labels,remote)])-set(held['line'])
        err=residual(fit,held)
        for j in range(1,1<<len(remote)):
            subset=[label for b,label in enumerate(remote) if j&(1<<b)]
            sub=np.isin(lab,subset)
            held_rms=np.sqrt(np.mean(err[sub]**2))
            joint=makefit(np.r_[train,held[sub]],seed.epoch,fit.state)
            el=elements(joint.state)
            if j==(1<<len(remote))-1:
                np.testing.assert_allclose([held_rms,joint.rms],[r.held,r.joint],atol=1e-5)
            ok=held_rms<.5 and joint.rms<.3 and el['a']>0 and el['r']>28
            fits.append(dict(seed=r.seed,training=want,remote=mask(subset),visits=len(subset),
                             held=held_rms,joint=joint.rms,passed=ok))
            if ok:
                accepted=keep&((all_masks&mask(remote))==mask(subset))
                passing+=accepted
                if len(subset)>=2:passing2+=accepted
    label=name.replace(' ','_')
    table=pd.DataFrame(fits)
    table.to_csv(DATA/(label+'_remote.csv'),index=False)
    print(name,'visits',n,'masks',len(passing),'fits',len(fits),'pass',table.passed.sum(),
          'worst held',round(table.held.max(),4),'worst joint',round(table.joint.max(),4))
    count=np.array([x.bit_count() for x in range(len(all_masks))])
    df=pd.DataFrame(dict(mask=all_masks,kept=count,seed=seeding>0,one=passing>0,two=passing2>0))
    summary=df.groupby('kept').agg(total=('mask','size'),seeds=('seed','sum'),
                                    verified=('one','sum'),twice=('two','sum'))
    print(summary.to_string())
    summary.to_csv(DATA/(label+'_survival.csv'))
    print('loss probability, seed, verified, verified with two remote visits')
    for loss in [.1,.25,.5,.75]:
        prob=(1-loss)**count*loss**(n-count)
        np.testing.assert_allclose(prob.sum(),1)
        print(loss,*[round(prob[x>0].sum(),6) for x in (seeding,passing,passing2)])
    def status(keys):
        remaining=len(all_masks)-1-mask(keys)
        return int(seeding[remaining]),int(passing[remaining])
    dates=Time([a['mjd'][labels==q].mean() for q in visits],format='mjd').isot
    for date,k in zip(dates,visits):
        if status([k])[1]==0:print('essential',date[:10],a['code'][labels==k][0].decode())
    # A season is a connected group with no consecutive gap above 140 days.
    first=np.r_[True,np.diff(Time(dates).mjd)>140]
    for season in np.unique(first.cumsum()):
        k=first.cumsum()==season
        print('omit season',dates[k][0][:10],dates[k][-1][:10],status(np.array(visits)[k]))
    print('omit site',[(code.decode(),status(labels[a['code']==code])) for code in np.unique(a['code'])])
    assert passing[-1]==len(out[out.decoded==name])

def run():
    orig=rows()
    seeds,_=load_seeds('mixed')
    hits=pd.read_csv(DATA/'mixed/cube.csv')
    out=pd.read_csv(DATA/'mixed/decoded.csv')
    for case,name in enumerate(names):
        analyze(name,case,orig,seeds,hits,out)

if __name__=='__main__':
    if '--prepared' in sys.argv:run()
    else:
        env=dict(os.environ,SKY_DATA=str((DATA/'mixed-control').resolve()))
        subprocess.run([sys.executable,'-u','attrition.py','--prepared'],env=env,check=True)
