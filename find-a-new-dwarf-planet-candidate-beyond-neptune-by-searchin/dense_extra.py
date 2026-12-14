"""Restore all same-season support and check the crowded-field quartets."""
from survey_bound import profile,ROOT
from b1_orbit import solve
from b1_full import test
from types import SimpleNamespace
from sky import norm,vec,AS,elements
from known import Catalog
from survey_expected import exact
import pandas as pd,numpy as np


def trial(rows,s,cat):
    base=rows.loc[s.ids.split()].copy()
    more=rows.loc[s.more.split()].copy()
    initial=profile(base)
    u=pd.concat([base,more]).sort_values('mjd').reset_index()
    u['station']='W84'
    f=solve(u,SimpleNamespace(**initial))
    e=elements(f.state)
    out=dict(seed=s.seed,rms=f.rms,bound=e['a']>0,r=e['r'],peri=e['q'],H=s.H,
             n=len(u),span=np.ptp(u.mjd),maximum=max(norm(f.res)),ids=' '.join(u.id))
    if not out['bound'] or f.rms>.35:return out
    name,dist=cat.near(u.mjd.iloc[0],'W84',u.ra.iloc[0],u.dec.iloc[0],1)[0]
    out['catalog']=name
    out['sep']=dist
    if dist<300:
        rd,_=exact(cat,np.flatnonzero(cat.name==name)[0],u.mjd.to_numpy())
        out['catalog_max']=max(norm(vec(*rd.T)-vec(u.ra,u.dec))*AS)
    epochs=np.cumsum(np.diff(u.mjd,prepend=u.mjd.iloc[0])>.4)
    misses=[]
    for epoch in np.unique(epochs):
        v=u[epochs!=epoch]
        g=solve(v,f)
        delta,_=test(g,u[epochs==epoch])
        misses.append(max(delta))
    out['hold']=max(misses)
    return out


def run():
    cat=Catalog()
    out=[]
    for key,src in [('dense','dense'),('prefix28','dense28')]:
        tables=sorted((ROOT/key).glob('*-result.csv'))
        w=pd.concat([pd.read_csv(t).assign(band=t.name.split('-')[0]) for t in tables])
        w=w[w.extra>0].copy()
        ids=set(' '.join(w.ids+' '+w.more).split())
        x=pd.concat([a[a.id.isin(ids)] for a in pd.read_csv(ROOT/src/'all.csv.gz',chunksize=150000)])
        x=x.drop_duplicates('id').set_index('id')
        for s in w.itertuples():
            try:d=trial(x,s,cat)
            except Exception as e:
                print('failed',key,s.seed,str(e)[:100],flush=True)
                continue
            print(key,s.seed,round(d['rms'],3),d['bound'],d.get('hold'),d.get('catalog_max'),flush=True)
            out.append(dict(field=key,band=s.band,**d))
    a=pd.DataFrame(out)
    a.to_csv(ROOT/'dense-extra.csv',index=False)
    print('trials',len(a),'bound',sum(a.bound),'rms below .35',sum(a.bound&(a.rms<.35)),
          'and held under 1',sum(a.hold<1) if 'hold' in a else 0)


if __name__=='__main__':run()
