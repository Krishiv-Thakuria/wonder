"""Offline arithmetic audit. Uses the Python standard library only.

This starts with the public per-track errors. It can detect incorrect aggregation,
sample counts and signs. It cannot detect upstream tracking or modelling errors.
"""
import csv
from collections import Counter, defaultdict
from math import comb, isclose, isfinite
from pathlib import Path
from statistics import fmean

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'


def read(name):
    with (OUT/(name+'.csv')).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def check(value,label):
    if not value:
        raise ValueError(label)


def same(a,b,label):
    check(isclose(float(a),float(b),abs_tol=2e-8,rel_tol=1e-8), (label,a,b))


def group(rows,cols):
    groups=defaultdict(list)
    for row in rows:
        groups[tuple(row[c] for c in cols)].append(row)
    return groups


def binomial(w,n):
    return min(1,2*sum(comb(n,k) for k in range(min(w,n-w)+1))/2**n)


def audit_one(summary,rows,cluster_only=False):
    m,r=summary['model'],summary['reference']
    cluster=group(rows,['cluster'])
    check(len(cluster)==int(summary['clusters']),('cluster count',summary))
    if not cluster_only:
        check(len(rows)==int(summary['tracks']),('track count',summary))
        check(len(group(rows,['study','animal']))==len(rows),('duplicate',summary))
        check(sum(int(t['n']) for t in rows)==int(summary['origins']),('origins',summary))
        check(len(group(rows,['study']))==int(summary['tables']),('tables',summary))
        check(len(group(rows,['species']))==int(summary['taxa']),('taxa',summary))

    def mean_for(rs,name):
        if cluster_only:
            check(len(rs)==1,'duplicate cluster')
            return float(rs[0][name])
        return fmean(fmean(float(x[name]) for x in table) for table in group(rs,['study']).values())

    values=[(mean_for(items,m),mean_for(items,r)) for items in cluster.values()]
    delta=[b-a for a,b in values]
    check(all(isfinite(x) for x in delta),('non-finite',summary))
    same(summary['loss'],fmean(a for a,_ in values),m)
    same(summary['baseline'],fmean(b for _,b in values),r)
    same(summary['gain'],fmean(delta),(m,r))
    check(float(summary['lo'])<=float(summary['hi']),('invalid interval',summary))
    # Input CSVs can be rounded to 10 significant digits. Allow for signs
    # obscured by that rounding and recompute the p-value from reported counts.
    win,n=int(summary['win']),int(summary['nonzero'])
    check(sum(x>2e-9 for x in delta)<=win<=sum(x>=-2e-9 for x in delta),('wins',summary))
    check(sum(x< -2e-9 for x in delta)<=n-win<=sum(x<=2e-9 for x in delta),('losses',summary))
    same(summary['sign_p'],binomial(win,n),'two-sided sign test')
    return values


def catalog():
    with (ROOT/'studies.csv').open(encoding='utf8',newline='') as f:
        studies=list(csv.DictReader(f))
    check(Counter(t['split'] for t in studies)=={'dev':49,'test':49,'reserve':49},'split sizes')
    lookup={t['id']:t for t in studies}
    check(len(lookup)==147,'duplicate study id')
    seen={}
    for t in studies:
        for k,v in [('cluster',t['cluster']),('source',t['id'].split('_')[0]),('doi',t['doi']),
                    ('species',' '.join(t['species'].lower().split()[:2]))]:
            if v:
                check(seen.setdefault((k,v),t['split'])==t['split'],('overlap',k,v))
    return lookup


def audit():
    lookup=catalog()
    n=0
    holdouts=[]
    primary=[]
    for split in ['test','reserve','carnivores','ducks']:
        pairs=[('shrinkage','shrinkage_stats')]
        if split!='ducks':
            pairs+=[('tomorrow','tomorrow_stats'),('reversal','reversal_stats')]
        if split in ('test','reserve'):
            pairs+=[('main double gap','inference'),('daily','daily_stats'),
                    ('order','order_stats'),('flexible','flexible_comparisons'),
                    ('endpoints','endpoint_stats'),('horizon_losses','horizon_stats'),
                    ('noise','noise_stats')]
        for files,table in pairs:
            data=[t for key in files.split() for t in read(split+'_'+key)]
            if table=='inference':
                for t in data:
                    meta=lookup[t['study']]
                    check((meta['split'],meta['cluster'],meta['species'])==
                          (split,t['cluster'],t['species']),('metadata',t['study']))
                holdouts.extend(t for t in data if t['scenario']=='main')
            scenarios=group(data,['scenario'])
            for row in read(split+'_'+table):
                rows=scenarios[row['scenario'],]
                values=audit_one(row,rows,table=='horizon_stats')
                n+=1
                key=row['model'],row['reference']
                if table=='inference' and row['scenario']=='main' and key in [('field','local'),('stack','strong')]:
                    wins=sum(a<b for a,b in values)
                    check(wins==int(row['win']) and all(a!=b for a,b in values),'primary signs')
                    check(float(row['lo'])>0 and float(row['sign_p'])<.025,'primary failed')
                    gain=1-fmean(a for a,_ in values)/fmean(b for _,b in values)
                    same(gain,row['relative'],'primary ratio')
                    primary.append((split,key))
                    print(f'{split:7} {key[0]:6} vs {key[1]:7} {gain:.2%}  {wins}/{len(values)} clusters')
    totals=(len(holdouts),sum(int(x['n']) for x in holdouts),
            *(len(group(holdouts,[k])) for k in ['study','species','cluster']))
    check(totals==(465,1252511,90,70,52),('holdout totals',totals))
    check(len(set(primary))==len(primary)==4,'missing primary comparisons')
    print(f'Checked {n} aggregate comparisons. Main cohort {totals[0]} tracks, {totals[1]:,} forecasts.')
    print('Uses published losses. To regenerate the intervals and verify raw inputs, see README.md.')


if __name__=='__main__':
    audit()
