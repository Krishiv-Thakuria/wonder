"""Refit three-visit hypotheses without the predicted NSC position."""
import argparse,json,time
from functools import lru_cache
import numpy as np,pandas as pd
from survey_back import folder,survey_type
from sky import DATA,rows,dtype,norm,elements
from quick import Rapid
from fink_follow import pack
from bridge import keys
from refit import makefit
from verify_visits import residual
from survey_api import ROOT


@lru_cache(maxsize=1)
def name_index():
    w=rows()
    ix=np.argsort(w['name'],kind='stable')
    return ix,w['name'][ix]


def extras(train):
    w=rows()
    ix,labels=name_index()
    more=[]
    for v in train:
        a,b=labels.searchsorted(v['name']),labels.searchsorted(v['name'],side='right')
        sub=ix[a:b]
        y=w[sub]
        use=(y['code']==v['code'])&(abs(y['mjd']-v['mjd'])<90)&~np.isin(y['line'],train['line'])
        more.extend(sub[use])
    return w[np.unique(np.array(more,dtype=int))]


def batches(tag,use):
    start=0
    for file in sorted((DATA/tag).glob('batch*.csv')):
        d=pd.read_csv(file)
        j,k=np.searchsorted(use,[start,start+len(d)])
        if j<k:
            a=d.iloc[use[j:k]-start].copy()
            a.index=use[j:k]
            yield a
        start+=len(d)
    assert start==(DATA/tag/'seeds.bin').stat().st_size//80


def check(tag,rapid):
    m=np.memmap(folder/'obs.bin',dtype=survey_type,mode='r')
    raw=rows()
    h=pd.read_csv(folder/(tag+'.csv'))
    w=DATA/tag
    ix=np.load((w if (w/'obsid.npy').exists() else DATA)/'obsid.npy')
    sel=pd.read_csv(w/'selected.csv',dtype={'name':str,'code':str},keep_default_na=False)
    groups=h.groupby('seed').row.agg(list)
    print(tag,len(h),'positions',len(groups),'seeds',flush=True)
    out=[]
    fail=[]
    result=folder/(tag+'-result.csv')
    for batch in batches(tag,np.asarray(groups.index)):
        for q in batch.itertuples():
            ids=[q.i,q.j,q.k]
            take=sel.iloc[ids]
            index=np.concatenate([ix[r.start:r.start+r.n] for r in take.itertuples()])
            train=raw[index]
            assert np.allclose([np.mean(raw[ix[r.start:r.start+r.n]]['mjd']) for r in take.itertuples()],
                               take.mjd.values,rtol=0,atol=.5)
            test=m[groups.at[q.Index]]
            test=test[np.unique(test['name'],return_index=True)[1]]
            t=test.astype(dtype)
            u,weights=pack(np.r_[train,t])
            state=np.ascontiguousarray([getattr(q,k) for k in keys])
            try:
                s,err=rapid.fit(state,q.epoch,u,len(train),weights)
                delta=err[len(train):]
                if min(delta)>1.2:continue
                near=t[delta<=1.2]
                v=np.r_[train,near]
                a,b=pack(v)
                z,post=rapid.fit(s,q.epoch,a,len(v),b)
                if np.mean(post**2)**.5>.38 or elements(z)['a']<=0:continue
                f=makefit(train,q.epoch,s)
                g=makefit(v,q.epoch,z)
                alt=extras(train)
                miss=residual(f,near)
                conflict=residual(g,alt) if len(alt) else np.empty(0)
                el=elements(g.state)
                label=' '.join(x.decode().strip() for x in test['name'][delta<=1.2])
                span=np.ptp(v['mjd'])/365.25
                rec=dict(seed=q.Index,prior=f.rms,rms=g.rms,held=min(miss),
                         worst=max(miss),other=max(conflict,default=0.),added=len(near),
                         more=len(alt),n=len(v),q=el['q'],a=el['a'],r=el['r'],H=q.H,
                         span=span,ids=label,labels=' '.join(take.name))
                out.append(rec)
                print(tag,q.Index,'rms',round(g.rms,3),'held',round(min(miss),3),
                      'H',round(q.H,2),'conflict',round(rec['other'],2),label,flush=True)
                np.savez(folder/f'{tag}-{q.Index}.npz',state=g.state,cov=g.cov,epoch=g.epoch,
                         train=train,additional=near,extra=alt)
            except (ValueError,np.linalg.LinAlgError,FloatingPointError) as err:
                fail.append([q.Index,repr(err)[:80]])
    pd.DataFrame(out).to_csv(result,index=False)
    stats=dict(tag=tag,hits=len(h),unique=len(groups),failed=len(fail),fit=len(out),
               survivors=sum(r['held']<.6 and r['other']<2 and r['rms']<.30 and
                        r['a']>0 and r['q']>15 and r['r']>28 for r in out))
    (folder/(tag+'-summary.json')).write_text(json.dumps(stats,default=int))
    print(stats,flush=True)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--minutes',type=float,default=0.)
    args=cli.parse_args()
    end=time.time()+60*args.minutes
    rapid=Rapid(tag='back-'+folder.name)
    while True:
        for tag in ['sparse','brief','pivot','far','lone','lone_short']:
            if not (folder/(tag+'.csv')).exists() or (folder/(tag+'-summary.json')).exists():continue
            check(tag,rapid)
        if time.time()>=end or (ROOT/'halt').exists():break
        time.sleep(50)
