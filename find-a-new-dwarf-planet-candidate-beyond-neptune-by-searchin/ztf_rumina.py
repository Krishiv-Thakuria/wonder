"""Transfer a detected two-field orbit to ungrouped ZTF positions."""
from pathlib import Path
import argparse,json,time
import pandas as pd,numpy as np
from ztf_review import folder,site,data,fit,predict,norm,AS,vec,Fit,root
from ztf_sweep import fields,get,objects
from ztf_controls import shifts
from sky import basis,unit,elements
from duplicate import archive
from known import Catalog
from proximity import state
from ztf_follow import photometry,measure

out=root/'rumina'
saved=Path('measurements')


def find(start,stop):
    packets=[]
    counts=[]
    for i in range(start,stop):
        w=folder(i)
        if not (w/'checked.json').exists():raise ValueError(i)
        q=pd.DataFrame(json.loads((w/'checked.json').read_text()))
        n=json.loads((w/'run.json').read_text())
        n['tile']=i
        n['sets']=n.pop('counts')[-1]
        n['trials']=len(q)
        if len(q):
            packets.append(q)
            n['five']=int(sum(q.nights>=5))
            n['predicted']=int(sum(q.get('additional',pd.Series(dtype=float))>0))
        counts.append(n)
    b=pd.DataFrame(counts)
    print('fields',len(counts),'inputs',b.raw.sum(),'kept',b.kept.sum(),'sets',b.sets.sum(),
          'groups',b.groups.sum(),'trials',b.trials.sum(),'at least five nights',b.five.sum(),flush=True)
    a=pd.concat(packets,ignore_index=True)
    c=a[(a.catalog<1.)&(a.catmax<1.5)]
    print('identified',len(c),'groups',c.nearest.value_counts().to_dict(),flush=True)
    pieces=[]
    for r in c[c.nearest.str.contains('Rumina')].itertuples():
        x=data(folder(r.tile))
        pieces.append(x[x.id.isin(r.ids.split())].assign(tile=r.tile))
    b.to_csv(out/'fields.csv',index=False)
    a.to_csv(out/'checks.csv',index=False)
    train=pd.concat(pieces,ignore_index=True).drop_duplicates('id').sort_values('mjd')
    print('training',len(train),'nights',train.mjd.astype(int).nunique(),'arc',np.ptp(train.mjd),flush=True)
    return train


def project(train,start,stop):
    f=fit(train,limits=(58000,61600))
    print('fit',f.rms,elements(f.state),flush=True)
    total=np.zeros(9,dtype=int)
    kept=[]
    for i in range(start,stop):
        x=get(objects(*fields()[i])).rename(columns={'oid':'id','meanra':'ra','meandec':'dec','firstmjd':'mjd'})
        x=x[~x.id.isin(train.id)].assign(tile=i)
        t,ix=np.unique(x.mjd,return_inverse=True)
        rd,c,_=f.predict(t,site)
        v=vec(*rd.T)
        b=basis(v)[:,:2]
        obs=vec(x.ra,x.dec)
        x['sep']=AS*norm(v[ix]-obs)
        x['sigma']=np.sqrt(np.maximum(0,np.linalg.eigvalsh(c)[:,1]))[ix]
        x['newdate']=~x.mjd.astype(int).isin(train.mjd.astype(int))
        hits=(x.sep<1.5)
        total[0]+=sum(hits)
        for k,s in enumerate(shifts):
            p=unit(v+np.einsum('i,nij->nj',s,b)/AS)
            total[k+1]+=sum(AS*norm(p[ix]-obs)<1.5)
        if hits.any():
            print('field',i,'extra',sum(hits),'new date',sum(x.newdate&hits),'median miss',x.sep[hits].median(),flush=True)
            kept.append(x[hits])
    print('totals',total.tolist(),flush=True)
    (out/'counts.json').write_text(json.dumps(total.tolist()))
    extra=pd.concat(kept).sort_values('mjd') if kept else train.iloc[:0].copy()
    return pd.concat([train.assign(seed=True),extra.assign(seed=False)],ignore_index=True).drop_duplicates('id')


def check(q,known,live):
    tr=q[q.seed].sort_values('mjd')
    y=q[~q.seed].sort_values('mjd')
    f=fit(tr,limits=(58000,61600))
    if len(y):
        e,s=predict(f,y)
        np.testing.assert_allclose(y.sep,e,atol=.0001)
        print('independent',len(y),'dates',y.mjd.astype(int).nunique(),'more than 180d from training',sum(abs(y.mjd.values[:,None]-tr.mjd.values).min(axis=1)>180))
    cat=Catalog()
    k=next(i for i,n in enumerate(cat.name) if n.endswith(' Rumina'))
    model=Fit(q.mjd.values,site,q.ra.values,q.dec.values,.2,epoch=cat.t[k])
    v=model.evaluate(state(cat,k),model.t,model.obs)[0]
    q['known']=norm(v-model.v)*AS
    if len(known):
        q['dt_arch']=abs(q.mjd.values[:,None]-known.mjd.values).min(axis=1)*86400
    else:q['dt_arch']=np.inf
    print('available I41',len(known),'same exposure within 30s',sum(q.dt_arch<30),
          'catalog inside 1.25',sum(q.known<1.25),'worst',q.known.max(),flush=True)
    use=q[(q.known<1.25)&(q.isdiffpos==1)&(q.dr<.5)&(q.dt<2)].sort_values('mjd')
    g=fit(use,f)
    print('selected',len(use),'dates',use.mjd.astype(int).nunique(),'span',np.ptp(use.mjd),
          'rms',g.rms,'worst',max(norm(g.res)),'V proxy',np.median(use.V),flush=True)
    if live:q.to_csv(out/'positions.csv',index=False)


def live(start,stop):
    out.mkdir(exist_ok=True,parents=True)
    tr=find(start,stop)
    q=project(tr,start,stop)
    z=measure(q,photometry(sorted(q.id)))
    b=archive('145451')
    x=b[b['code']==b'I41']
    known=pd.DataFrame({'mjd':x['mjd']})
    known.to_csv(out/'dates.csv',index=False)
    print('MPC archive total',len(b),flush=True)
    check(z,known,True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--stop',type=int,default=24)
    a=p.parse_args()
    if a.live:live(6,a.stop)
    else:check(pd.read_csv(saved/'rumina-positions.csv'),pd.read_csv(saved/'rumina-dates.csv'),False)
