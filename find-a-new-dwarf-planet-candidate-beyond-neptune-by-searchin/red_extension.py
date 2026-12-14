"""Audit the next six blocks independently of the 18-block comparison."""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from crowded_six import out,cols,holdout
from survey_long import folder

saved=Path('measurements')
prefix='z-next-'


def build():
    for key,old in [('blocks','z-blocks'),('audit','crowded-z'),('refit','z-refit')]:
        q=pd.read_csv(out/('z-'+key+'.csv'))
        base=pd.read_csv(saved/(old+'.csv'))
        by='block' if key=='blocks' else 'path'
        assert set(base[by])<=set(q[by])
        plus=q[~q[by].isin(base[by])].copy()
        assert len(plus)+len(base)==len(q)
        plus.to_csv(out/(prefix+key+'.csv'),index=False)
    x=pd.read_csv(out/'z-six.csv')
    ids=set(' '.join(plus.ids).split())
    x=x[x.id.isin(ids)]
    assert len(x)==len(ids)
    x.to_csv(out/(prefix+'positions.csv'),index=False)
    paths=[]
    for r in plus[plus.hold<1].itertuples():
        k='dense28-'+r.path+'-'+'-'.join(r.added.split())
        result=json.loads((folder/(k+'.json')).read_text())
        result['nominal']=len(pd.read_csv(folder/(k+'-near.csv')))
        paths.append(result)
    (out/(prefix+'history.json')).write_text(json.dumps(paths,indent=2)+'\n')


def report(folder):
    def read(tag):return pd.read_csv(folder/(prefix+tag+'.csv'))
    a=read('audit')
    b=read('blocks')
    z=read('refit')
    x=read('positions').set_index('id')
    prev=pd.read_csv(saved/'crowded-z.csv')
    old=pd.read_csv(saved/'z-blocks.csv')
    visits=pd.read_csv(saved/'z-visits.csv')
    full=pd.concat([old,b])
    used=visits.block.isin([int(t[6:]) for t in full.block])
    assert full.block.is_unique and pd.concat([prev,a]).key.is_unique
    print('blocks',len(b),'combined',len(full),'visits',used.sum(),'detections',visits[used].rows.sum())
    print('starting quartets',b.total.sum(),'combined',full.total.sum())
    for tag,t in [('extra',a),('combined',pd.concat([prev,a]))]:
        print(tag,'distinct',len(t),'fast',sum(t.fast>0),'predictions',int(t.tests.sum()),
              'matches',[int(t['count'+str(i)].sum()) for i in range(9)])
    assert set(a[a.count0>0].path)==set(z.path)
    print('new trials',len(z),'added sets',sum(z.hold<1))
    paths=a.set_index('path')
    for r in z.itertuples():
        sel=paths.loc[r.path]
        d=x.loc[r.ids.split()].sort_values('mjd')
        assert set(r.ids.split())==set(sel.ids.split()+r.added.split())
        v=holdout(d,sel.epoch,sel[cols].values.astype(float))
        assert abs(v['rms']-r.rms)<1.e-5
        assert (v.get('hold',np.inf)<1)==(r.hold<1)
        if r.hold<1:
            print('path',r.path,'days',round(r.span,2),'distance',round(v['r'],3),
                  'H',round(v['H'],3),'RMS',round(v['rms'],4),'hold',round(v['hold'],4))
            print(d[['mjd','filter','mag','flags','err']].round(4).to_string())
    history=json.loads((folder/(prefix+'history.json')).read_text())
    assert {tuple(sorted(row['ids'])) for row in history}=={tuple(sorted(s.split())) for s in z[z.hold<1].ids}
    for row in history:
        print('historical',row['nominal'],'orbital states',row['states'],'nearby',row['corridor'],
              'groups',row['candidates'],'solutions',len(row['solutions']))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    live=p.parse_args().live
    if live:build()
    report(out if live else saved)
