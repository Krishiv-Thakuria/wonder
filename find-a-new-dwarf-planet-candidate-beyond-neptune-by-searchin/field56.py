"""Revisit the high-cadence field at 150.5°, +2° with all passbands together."""
import argparse
import numpy as np,pandas as pd
from survey_api import ROOT
from survey_download import fields,get
from survey_fields import exposures
from survey_match import search,build,prepare
from quartet_profile import grid,build as compile_grid,Extra,INDEX
from middle_pair import select,search as bridge,build as compile_pair


def main(short):
    field=dict(fields())[56]
    get(56,field)
    exp=exposures().sort_values('mjd').reset_index(drop=True)
    side=ROOT/'wide'
    out=ROOT/'dense56'
    out.mkdir(exist_ok=True)
    if not (side/'0056.json').exists():
        search(build(wide=True),56,field,exp,'wide')
    print((side/'0056.json').read_text())
    d=pd.read_csv(side/'0056.sources.csv.bz2')
    s=pd.read_csv(side/'0056.csv.gz')
    ids=s[INDEX].values
    f=compile_grid(out/'grid56.so')
    extra=Extra(d)
    t,st,r,H,g=grid(f,d,ids)
    s['H']=H
    s['r']=r
    s['rms4']=g[:,0]
    print('total',len(s),'elliptic',sum(np.isfinite(r)),'under .28',sum(g[:,0]<=.28))
    print('span>8',sum(s.span>8),'and rms<.28',sum((s.span>8)&(g[:,0]<=.28)))
    use=np.flatnonzero(g[:,0]<=.28)
    rows=[]
    for i in use:
        a=d.iloc[ids[i]]
        n,more,nights,delta=extra.check(st[i],t[i],a.mjd.values,a.V.median())
        rows.append(dict(seed=i,ids=' '.join(a.id),extra=n,more=more,closest=delta,nights=n))
    x=pd.DataFrame(rows).merge(s.reset_index().rename(columns={'index':'seed'}),on='seed')
    x.to_csv(out/'wide-result.csv',index=False)
    print('independent night',sum(x.extra>0),'with span>8',sum((x.extra>0)&(x.span>8)))
    print(x[x.extra>0][['seed','H','r','span','rms4','extra','nights','closest']].round(4).head(15).to_string(index=False))
    if short:return
    # Offset calendar-year boundaries by six months for Jan-Apr observing seasons.
    q=prepare(pd.read_csv(ROOT/'fields'/'0056.csv.gz'),exp,wide=True)
    a=select(q)
    print('middle pair input',len(a),flush=True)
    folder=out/'bridge'
    b=compile_pair(folder)
    bridge(b,'056',q,a,field[:2],folder,offset=51544.+182.625)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--short',action='store_true')
    main(parser.parse_args().short)
