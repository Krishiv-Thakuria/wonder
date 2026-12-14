"""Propagate selected fits with DOP853, including all same-visit rows.

The accelerated scan is a computational prefilter. Rebuild each selected
training set from the MPC input. Compare positions left out of the orbit,
then look for contradictory rows taken within 12 hours and within 90 days.
"""
from quick import subset
from refit import makefit
from tracks import load,group_rows
from sky import DATA,rows,AS,norm,vec,elements
from bridge import keys
import numpy as np,pandas as pd,time,argparse,csv

def residual(f,data):
    rd,_,_=f.predict(data['mjd'],data['code'])
    return norm(vec(*rd.T)-vec(data['ra'],data['dec']))*AS

def run(tag,strict=False):
    folder=DATA/tag
    e,a,s=subset(tag)
    d=pd.read_csv(folder/'rapid.csv')
    good=d.query('joint<.30 and a>0 and r>28').sort_values('held')
    if strict:good=good[good.held<.5]
    print('shortlist',len(good),'below .5 held',sum(good.held<.5),flush=True)
    if not len(good):return
    tracks,idx=load()
    if (folder/'obsid.npy').exists():
        tracks=s
        idx=np.load(folder/'obsid.npy')
    data=rows()
    order=np.argsort(data['name'],kind='stable')
    sorted_names=data['name'][order]
    def byname(name):
        l=sorted_names.searchsorted(name)
        r=sorted_names.searchsorted(name,side='right')
        return data[order[l:r]]
    out=[]
    start=time.monotonic()
    details=[]
    for j,p in enumerate(good.itertuples()):
        r=a.loc[p.seed]
        visit=r[['i','j','k']].to_numpy(dtype=int)
        x=group_rows(tracks,idx,s.orig.values[visit])
        test=data[e[e.seed==p.seed].row.values]
        f=makefit(x,r.epoch,r[keys].values.astype(float))
        dif=residual(f,test)
        held=np.mean(dif**2)**.5
        raw=np.r_[x,test]
        g=makefit(raw,r.epoch,f.state)
        el=elements(g.state)
        extra=[]
        for name in np.unique(raw['name']):
            obs=byname(name)
            same=raw[raw['name']==name]
            for code in np.unique(same['code']):
                b=obs[obs['code']==code]
                ts=same['mjd'][same['code']==code]
                gap=abs(b['mjd'][:,None]-ts).min(axis=1)
                select=(gap<90)&~np.isin(b['line'],raw['line'])
                if select.any():
                    dist=residual(g,b[select])
                    for row,dt,err in zip(b[select],gap[select],dist):
                        extra.append((dt,err))
                        details.append(dict(seed=p.seed,name=name.decode().strip(),code=code.decode(),
                                            mjd=row['mjd'],gap=dt,sep=err,mag=row['mag']))
        nearby=[err for dt,err in extra if dt<.5]
        mag=raw['mag']
        mag=mag[(mag>5)&(mag<32)]
        out.append(dict(seed=p.seed,training=f.rms,joint=g.rms,held=held,quick_joint=p.joint,quick_held=p.held,
                        points=len(raw),n_test=len(test),n_extra=len(extra),n_visit=len(nearby),
                        max90=max([err for dt,err in extra],default=0.),max12h=max(nearby,default=0.),
                        a=el['a'],q=el['q'],inc=el['inc'],radius=el['r'],H=r.H,
                        years=np.ptp(raw['mjd'])/365.25,spread=np.ptp(mag) if len(mag) else np.nan,
                        labels=p.labels,other=' '.join(n.decode().strip() for n in np.unique(test['name']))))
        if j%10==0:
            pd.DataFrame(out).to_csv(folder/'independent.csv',index=False)
            print(j,round(time.monotonic()-start,2),flush=True)
    final=pd.DataFrame(out)
    final.to_csv(folder/'independent.csv',index=False)
    pd.DataFrame(details).to_csv(folder/'other.csv',index=False)
    print('largest solver differences',abs(final.held-final.quick_held).max(),abs(final.joint-final.quick_joint).max())
    keep=final.query('joint<.30 and a>0 and radius>28 and held<.5')
    print('strict',len(keep),'same-visit contradiction above 2 arcsec',sum(keep.max12h>2),
          '90 day contradiction',sum(keep.max90>2))
    print(keep.round(4).to_string(index=False))
    print('remaining with no contradictory rows')
    print(final[final.max90<2].nsmallest(15,'held').round(4).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['pivot','sparse','wide','brief'])
    run(p.parse_args().tag)
