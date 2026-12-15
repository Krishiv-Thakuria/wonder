"""Merge related ZTF group pairs using shared detections before identification."""
from ztf_compare import prepare,evaluate,cols,Fit,fit,site,AS,vec,norm,elements
from ztf_review import identify,Catalog
from ztf_sparse import seasons
from ztf_sweep import fields,root
from ztf_controls import shifts
from ztf_sample import get,objects,path
from sky import unit,basis
import numpy as np,pandas as pd
import argparse,json
from pathlib import Path

work=root/'join'
saved=Path('measurements')


def unite(m):
    sets=[]
    for key in m.key:
        part=set(key.split())
        old=[]
        for h in sets:
            if h&part:part.update(h)
            else:old.append(h)
        sets=old+[part]
    return sorted(sets,key=lambda d:min(d))


def extend(f,d,stop):
    kept=[]
    counts=np.zeros(9,dtype=int)
    t=np.arange(58000.,61630.,10.)
    unitpos=f.predict(t,site)[0]
    for i in range(6,stop):
        ra,dec,r=fields()[i]
        if min(AS*norm(vec(*unitpos.T)-vec(ra,dec)))>(r+.5)*3600:continue
        sql=objects(ra,dec,r)
        if not path(sql).exists():raise ValueError(i)
        a=get(sql).rename(columns={'oid':'id','firstmjd':'mjd','meanra':'ra','meandec':'dec'})
        x=a[~a.id.isin(d.id)].copy()
        t,ix=np.unique(x.mjd.to_numpy(),return_inverse=True)
        rd,c,_=f.predict(t,site)
        v=vec(*rd.T)
        b=basis(v)[:,:2]
        u=vec(x.ra,x.dec)
        delta=AS*norm(v[ix]-u)
        use=delta<1.5
        counts[0]+=sum(use)
        for k,s in enumerate(shifts):
            p=unit(v+np.einsum('i,nij->nj',s,b)/AS)
            counts[k+1]+=sum(AS*norm(p[ix]-u)<1.5)
        if sum(use):
            kept.append(x[use].assign(sep=delta[use],tile=i))
    found=pd.concat(kept).drop_duplicates('id') if kept else d.iloc[:0]
    return found,counts


def run(stop,live):
    w=work if live else saved
    w.mkdir(exist_ok=True)
    def key(s):return w/('ztf-joins-'+s+'.csv')
    if live:
        z,x=prepare(6,stop)
        z.to_csv(key('groups'),index=False)
        x.to_csv(key('members'),index=False)
    else:z,x=pd.read_csv(key('groups')),pd.read_csv(key('members'))
    m,s=evaluate(z,x)
    packets=[]
    stats=[]
    cat=Catalog()
    for j,ids in enumerate(unite(m)):
        a=x[x.id.isin(ids)].sort_values('mjd')
        r=z[z.ids.map(lambda g:set(g.split())<=ids)].sort_values('rms').iloc[0]
        f=Fit(a.mjd.values,site,a.ra.values,a.dec.values,.2,epoch=r.epoch,limits=(57800,61700)).solve(r[cols].values.astype(float))
        print('connected',j,'points',len(a),'span',round(np.ptp(a.mjd),1),'rms',round(f.rms,4),flush=True)
        if live:
            b,counts=extend(f,a,stop)
            if len(b):packets.append(b.assign(label=j))
            stats.append(dict(label=j,counts=counts.tolist()))
        else:
            q=pd.read_csv(key('test'))
            b=q[q.label==j].copy()
            counts=json.loads((w/'ztf-joins-count.json').read_text())[j]['counts']
        if len(b):
            pos=f.predict(b.mjd.values,site)[0]
            sep=AS*norm(vec(*pos.T)-vec(b.ra,b.dec))
            assert max(abs(sep-b.sep))<.005
            print('predictions',len(b),'new dates',len(set(b.mjd.astype(int))-set(a.mjd.astype(int))),'maximum',max(sep),flush=True)
        u=pd.concat([a,b],ignore_index=True).sort_values('mjd')
        u['support']=u.support.fillna(0)
        near=identify(cat,u)
        g=fit(u,f,limits=(57800,61700))
        t=seasons(u.mjd.values,u.ra.iloc[0])
        print('test',j,counts,'visits',len(u),'nights',u.mjd.astype(int).nunique(),'seasons',len(np.unique(t)),
              'rms',round(g.rms,4),'r',round(elements(g.state)['r'],3),'ID',near,flush=True)
    if live:
        pd.concat(packets).to_csv(key('test'),index=False)
        (w/'ztf-joins-count.json').write_text(json.dumps(stats,indent=1)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--stop',type=int,default=109)
    cli=p.parse_args()
    run(cli.stop,cli.live)
