"""Replay fifth-night tests on detections lacking a broker match within 2 arcsec."""
import json,argparse
from pathlib import Path
import numpy as np,pandas as pd
from ztf_cross import folder,output,dest,grid,fields,cols,keys
from ztf_follow import trial
from ztf_pluto import run as pluto
from season_identify import hits
from sky import AS,vec,norm

saved=Path('measurements')


def expand(x):
    v=x.pop('hits')
    return dict(**x,**{'c'+str(j):k for j,k in enumerate(v)})


def freeze(stop=49,last=36):
    counts=[];tests=[];samples=[];cand=[];links=[]
    for i in range(6,stop):
        w=output/f'{i:03d}'
        counts.append(expand(json.loads((w/'stats.json').read_text())))
        if (w/'refits.csv').exists():
            a=pd.read_csv(w/'refits.csv')
            z=pd.read_csv(w/'seeds.csv.gz')
            d=pd.read_csv(w/'members.csv')
            samples.append(d)
            cand.extend(hits(d,output/'skybot'))
            for r in a.itertuples():
                q=z.iloc[r.trial]
                assert r.ids.startswith(q.ids+' ')
                tests.append(dict(tile=i,trial=r.trial,ids=q.ids,other=r.ids.split()[-1],epoch=q.epoch,rms=r.rms,
                                  **{k:q[k] for k in cols}))
        for j in range(6,last):
            field=fields()[i]
            center=grid()[j]
            if norm(vec(*field[:2])-vec(*center[:2]))*AS>6.9*3600:continue
            if not counts[-1]['colors']:continue
            p=folder/f'{i:03d}-{j:03d}'/'stats.json'
            links.append(expand(json.loads(p.read_text())))
    for tag,values in [('counts',counts),('trials',tests),('foreground',cand),('links',links)]:
        pd.DataFrame(values).to_csv(saved/('ztf-few-'+tag+'.csv'),index=False)
    pd.concat(samples,ignore_index=True).drop_duplicates('id').to_csv(saved/'ztf-few-input.csv',index=False)
    pd.read_csv(dest/'pluto'/'members.csv').to_csv(saved/'ztf-pluto.csv',index=False)
    nights=[]
    for j in range(6,last):
        t=json.loads((dest/f'{j:03d}'/'stats.json').read_text())
        t['sets']=t['sets'][-1]
        nights.append(t)
    pd.DataFrame(nights).to_csv(saved/'ztf-few-nightly.csv',index=False)


def report():
    def read(key):return pd.read_csv(saved/('ztf-few-'+key+'.csv'))
    for key,drop in [('counts',['tile','ra','dec','radius']),('links',['seed','target']),('nightly',['tile','ra','dec','radius'])]:
        x=read(key)
        print(key,len(x),x.drop(columns=drop).sum().astype('int64').to_dict())
    d=read('input').set_index('id')
    z=read('trials')
    assert len(z)==read('counts').c0.sum()
    for r in z.itertuples():
        row=trial(r,d)
        assert abs(row['rms']-r.rms)<1.e-5
        print(r.tile,r.trial,'rms',round(row['rms'],4),'spread',round(row['dV'],3),'hold',row.get('hold'))
    m=read('foreground')
    assert set(m.source)<=set(d.index)
    print(m.round(4).to_string(index=False))
    print('nonempty fields',read('nightly').query('groups>0').tile.to_list())
    pluto()


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    report()
