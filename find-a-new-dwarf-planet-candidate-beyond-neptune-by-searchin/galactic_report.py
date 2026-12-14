"""Compare the two source selections on exactly the same 13 fields."""
import argparse,json
from pathlib import Path
import pandas as pd
from galactic_fields import base,fields,fetch
from galactic_wider import pilot
from galactic_case import label

sample=Path('measurements/plane-summary.csv')


def make():
    w=fields().set_index('tile').rename(columns={'nights':'ranked_nights'})
    rows=[]
    for kind in ['bridge','relaxed']:
        for i in pilot:
            v=json.loads((base/kind/f'{i:03d}.json').read_text())
            counters=v.pop('counts')
            rows.append(dict(method=kind,tile=i,**w.loc[i].to_dict(),**v,
                pairs=counters[0],allowed=counters[1],combinations=counters[6],paths=counters[7]))
    a=pd.DataFrame(rows)
    a.to_csv(base/'summary.csv',index=False)
    return a


def report(a):
    assert a.groupby('tile').wide.nunique().max()==1
    for key,d in a.groupby('method'):
        assert sorted(d.tile)==pilot
        print(key,len(d),'fields',d[['wide','selected','seasons','refined','tested','extras','passed']].sum().to_dict())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--fetch',action='store_true')
    a=p.parse_args()
    if a.fetch:
        w=fields()
        fetch(w[w.tile.isin(pilot)],450)
    else:report(make() if a.live else pd.read_csv(sample))
