"""Record and replay the completed starting-visit blocks in the separate z search."""
import argparse,json
from pathlib import Path
import pandas as pd
from crowded_report import summary
from survey_api import ROOT
from dense_validation import out

sample=Path('measurements/z-blocks.csv')


def harvest():
    data=[]
    for path in sorted((ROOT/'blocks28/z').glob('*/*.json')):
        block=path.stem
        stats=path.parent/'profiles'/path.name
        table=out/'z'/(block+'.csv')
        if not stats.exists() or not table.exists():continue
        a=pd.read_csv(table)
        total,selected,passing,supported=json.loads(stats.read_text())
        endpoints,admitted,triples,quads,counts=json.loads(path.read_text())
        assert total==counts
        data.append(dict(block=block,endpoints=endpoints,admitted=admitted,triples=triples,
                         quads=quads,total=total,selected=selected,passing=passing,supported=supported,
                         trials=len(a),full=sum(a.held2<1.15),retained=sum(a.hold<1) if 'hold' in a else 0))
    z=pd.DataFrame(data)
    assert z.block.is_unique
    return z


def run(live,freeze):
    if freeze:
        a=harvest()
        a.to_csv(out/'z-blocks.csv',index=False)
    else:a=pd.read_csv(sample)
    assert a.block.is_unique
    if not live and not freeze:
        saved=pd.read_csv('measurements/crowded-z.csv')
        assert set(saved.block)<=set(a.block)
        assert len(saved)<=a.retained.sum()
    if live and not freeze:
        v=harvest().set_index('block').loc[a.block]
        assert (v.values==a.set_index('block').values).all()
    visits=pd.read_csv('measurements/z-visits.csv')
    assert (visits.block==(visits.rows.cumsum()-visits.rows)//6000*6000).all()
    blocks={int(x[6:]) for x in a.block}
    group=visits[visits.block.isin(blocks)]
    print('blocks',len(a),'out of 76')
    print('starting visits',len(group),'rows',int(group.rows.sum()),'of',int(visits.rows.sum()))
    print(a.drop(columns=['block']).sum().to_dict())
    ids=None
    if live or freeze:
        expected=0
        for name in a.block:
            w=pd.read_csv(out/'z'/(name+'.csv'))
            if 'hold' in w:expected+=sum(w.hold<1)
        assert expected==a.retained.sum()
        hits=pd.read_csv(out/'audited.csv')
        hits=hits[hits.band=='z']
        ids=set()
        for name in a.block:
            w=pd.read_csv(out/'z'/(name+'.csv'))
            if 'hold' in w:ids.update(' '.join(sorted(s.split())) for s in w[w.hold<1].ids)
        assert ids<=set(hits.key),'Run crowded_motion.py first'
    summary('z',live or freeze,a.block,ids)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    run(a.live,a.freeze)
