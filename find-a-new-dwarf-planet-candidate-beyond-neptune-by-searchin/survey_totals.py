"""Recompute search totals, keeping the overlapping tests separate."""
import argparse,json
import pandas as pd,numpy as np
from survey_api import ROOT
from sky import DATA


def reverse():
    all_records=[]
    for k in ['reverse','reverse2','reverse3']:
        folder=ROOT/k
        info=json.loads((folder/'info.json').read_text())
        print(k,'tiles',len(info['tiles']),'rows',info['total'])
        for tag in ['sparse','brief','pivot','far','lone','lone_short']:
            r=json.loads((folder/(tag+'-summary.json')).read_text())
            r['block']=k
            r['seeds']=(DATA/tag/'seeds.bin').stat().st_size//80
            r['within1']=int((pd.read_csv(folder/(tag+'.csv')).sep<1).sum())
            a=pd.read_csv(folder/(tag+'-audit.csv'))
            assert len(a)==r['survivors']
            r['omitted']=int((a.hold<1).sum())
            r['bound']=int(((a.hold<1)&(a.epochs==a.bound)).sum()) if len(a) else 0
            r['extra3']=int((a.best<3).sum()) if len(a) else 0
            r['extra1']=int((a.best<1).sum()) if len(a) else 0
            all_records.append(r)
    a=pd.DataFrame(all_records)
    a.to_csv(ROOT/'reverse-report.csv',index=False)
    print(a.groupby('block').sum(numeric_only=True).to_string())
    for p in sorted((ROOT/'cross').glob('*-refit.csv')):
        d=pd.read_csv(p)
        print(p.stem,len(d),'extra sightings within 1',sum(d.error<1))
    for n in ['veto','references','image-checks']:
        path=ROOT/'reverse'/(n+'.csv')
        if not path.exists():continue
        x=pd.read_csv(path)
        if 'distance' in x:
            print(n,len(x),'catalog replies',x.distance.notna().sum(),'inside 0.45',sum(x.distance<.45))
        if 'sn' in x:
            print(n,len(x),'measured',x.sn.notna().sum(),'maximum',x.sn.max())


def broad():
    for k in ['seasons','fifth']:
        x=pd.DataFrame([json.loads(p.read_text()) for p in (ROOT/k).glob('*.json')])
        print(k,len(x),'tiles',x.drop(columns=['tile']).sum().to_dict())
    a=pd.read_csv(ROOT/'fifth'/'audit.csv')
    print('five-point solutions',len(a),'unique sets',a.ids.nunique())
    print('catalog',sum(a.known_max<1),'fast',sum(a.fast))
    b=a[(a.known_max>=1)&~a.fast]
    print('q below 15',sum(b.peri<15),'remaining',b[b.peri>=15].tag.tolist())
    low=ROOT/'fifth'/'lowq.csv'
    if low.exists():
        z=pd.read_csv(low)
        print('low-q paths processed',len(z),'fast',sum(z.fast>0))
    for k in ['wide','dense','prefix28','dense28','quintet']:
        rows=[json.loads(p.read_text()) for p in (ROOT/'long').glob(k+'-*.json')]
        if not rows:continue
        x=pd.DataFrame(rows)
        print('longer',k,len(x),x[['states','corridor','fitted','candidates','truncated']].sum().to_dict(),
              'solutions',sum(x.solutions.map(len)))
    for k in ['dense','prefix28','dense28']:
        for file in (ROOT/k).glob('*-result.csv'):
            q=pd.read_csv(file)
            print(k,file.stem,len(q),'possible extra nights',sum(q.extra>0))
    v=pd.read_csv(ROOT/'dense/case-nsc.csv')
    print('high-density follow-up',len(v),'days',v.day.nunique(),
          'min same-exposure',v.minSame.min(),'min all',v.minAny.min())


def snapshot():
    a=pd.read_csv('measurements/reverse-report.csv')
    b=pd.read_csv('measurements/reverse-audit.csv')
    assert len(a)==18
    for r in a.itertuples():
        v=b[(b.tag==r.tag)&(b.block==r.block)]
        assert len(v)==r.survivors
        assert sum(v.hold<1)==r.omitted
        assert sum(v.best<3)==r.extra3 and sum(v.best<1)==r.extra1
    assert a.groupby('block').seeds.sum().nunique()==1
    print('seed families counted once',a.groupby('block').seeds.sum().iloc[0])
    print(a.groupby('block').sum(numeric_only=True).to_string())
    print('total checked',len(b),'max omitted below 1',sum(b.hold<1))
    print('further support inside 1',b[b.best<1].to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('section',choices=['reverse','broad','snapshot'])
    section=p.parse_args().section
    if section=='snapshot':snapshot()
    elif section=='reverse':reverse()
    else:broad()
