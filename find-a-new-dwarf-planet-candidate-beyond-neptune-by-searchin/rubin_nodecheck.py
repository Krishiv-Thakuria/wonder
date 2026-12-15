"""Audit a blind six-night search, keeping the original alert group identities."""
from rubin_nearby import *
from proximity import state
import argparse

def freeze():
    f,b,s=collect()
    u=pd.read_csv(six/'neighbors.csv')
    d=[]
    for p,q in unique(f,b):
        if p.sep<4:continue
        d.append(u[(u.tile==p.tile)&(u.case==p.case)&u.oid.isin(q.oid)].copy())
    raw=pd.concat(d,ignore_index=True)
    cat=Catalog()
    known=[]
    for name in f[f.sep<4].near.unique():
        j=np.flatnonzero(cat.name==name).item()
        known.append(dict(name=name,epoch=cat.t[j],**dict(zip(cols,state(cat,j)))))
    for name,frame in [('known',pd.DataFrame(known)),('counts',s),('neighbors',raw),('fits',f),('observations',b)]:
        frame.to_csv(saved/f'six-{name}.csv',index=False)

def read(name):
    return pd.read_csv(saved/f'six-{name}.csv')

def verify():
    s,f,b,u,k=map(read,['counts','fits','observations','neighbors','known'])
    print(s[['nodes','pairs','admissible','middle','triples','groups','tested','accepted']].sum().to_dict())
    assert len(f)==s.accepted.sum() and f.n.sum()==len(b)
    results=[]
    for p,q in unique(f,b):
        assert len(q)==p.n and q.visit.is_unique and q.measurement_id.is_unique
        a=Arc(q.assign(mjd=q.utc),'X05',list(cones())[p.tile][:2])
        g,el=solve(a,tuple(range(len(q))),p.r0)
        assert abs(g.rms-p.rms)<.0003 and abs(el['r']-p.r)<.08
        if p.sep<4.:
            r=k[k.name==p.near].iloc[0]
            h=Fit(q.utc,'X05',q.ra,q.dec,.14,epoch=r.epoch)
            v=h.evaluate(r[cols].values.astype(float),h.t,h.obs)[0]
            miss=AS*norm(v-h.v)
            print('catalog',p.near,len(q),p.days,'gaps',round(miss.max(),3),round(np.mean(miss**2)**.5,3),flush=True)
            results.append((p.near,len(q),miss.max()))
        else:
            y=u[(u.tile==p.tile)&(u.case==p.case)]
            assert set(q.measurement_id)<=set(y.measurement_id)
            metrics=[]
            for oid,d in y.groupby('oid'):
                if len(d)<3 or np.ptp(d.utc)>.33 or d.visit.nunique()!=len(d):continue
                speed,rms,hours,length=assess(d)
                lever=norm((d.utc.values-d.utc.mean())*24.)
                z=(speed-7.5)*lever/max(.12,rms)
                if rms<.15 and length>.75:
                    metrics.append((z,speed,rms,hours,oid,len(d)))
            print('unassigned',p.tile,p.case,'r',round(p.r,2),'H proxy',round(p.H,2),'strongest fast group',
                np.round(max(metrics)[:4],4) if metrics else None,'count',max(metrics)[-1] if metrics else 0,flush=True)
            assert metrics and max(metrics)[0]>5.
    print('catalog positions',sum(n for name,n,r in results),'maximum',max(r for name,n,r in results))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    verify()
