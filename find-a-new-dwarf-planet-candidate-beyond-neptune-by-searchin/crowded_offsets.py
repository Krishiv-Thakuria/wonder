"""Refit shifted coincidences with exactly the same cuts as central ones."""
from pathlib import Path
import argparse,time
import pandas as pd,numpy as np
from crowded_confirmation import offsets,cols,out
from crowded_six import extract,holdout
from pixels import project,unproject

center=(37.,-4.5)
saved=Path('measurements')


def paths():
    a=pd.concat([pd.read_csv(saved/('crowded-'+b+'.csv')) for b in ['gri','z']])
    a=a[(a.fast==0)&~(a.catalogMax<1)].copy()
    assert a.path.is_unique
    return a.set_index('path')


def collect(a):
    tables=[]
    for path,r in a.iterrows():
        d=pd.read_csv(out/'predictions'/(path+'.csv.gz'),dtype={'path':str})
        for j in range(len(offsets)):assert sum(d.control==j)==r['count'+str(j)]
        q=d[d.control.notna()][['path','control','id','sepMatch']].copy()
        tables.append(q)
    table=pd.concat(tables,ignore_index=True)
    table.control=table.control.astype(int)
    table.to_csv(out/'comparison-hits.csv',index=False)
    w=a.loc[table.path.unique()].copy()
    w['matches']=table.groupby('path').id.agg(' '.join)
    x=extract('comparison',w)
    return table,x


def refit(a,table,x):
    x=x.set_index('id')
    records=[]
    for control,d in table.groupby('control'):
        started=time.monotonic()
        for path,b in d.groupby('path'):
            r=a.loc[path]
            old=x.loc[r.ids.split()].copy()
            extra=b.id.tolist()
            for ids in [[i] for i in extra]+([extra] if len(extra)>1 else []):
                added=x.loc[ids].copy()
                if control:
                    xy=project(added[['ra','dec']].values,center)
                    added[['ra','dec']]=unproject(xy-offsets[control],center)
                measurements=pd.concat([old,added]).sort_values('mjd')
                state=r[cols].to_numpy(dtype=float)
                result=holdout(measurements,r.epoch,state)
                records.append(dict(path=path,band=r.band,control=control,added=' '.join(ids),
                                    ids=' '.join(sorted(measurements.index)),n=len(measurements),
                                    **{k:result[k] for k in ['r','a','q','H','rms','hold'] if k in result}))
        print('control',control,'seconds',round(time.monotonic()-started,2),flush=True)
    q=pd.DataFrame(records)
    out.mkdir(parents=True,exist_ok=True)
    q.to_csv(out/'comparison-refit.csv',index=False)
    return q


def report(q):
    for band,d in q.groupby('band'):
        truth=pd.read_csv(saved/(band+'-refit.csv'))
        seen=d[d.control==0].copy()
        # The central report orders simultaneous additions by distance.
        # Compare sets irrespective of input order.
        for table in [seen,truth]:
            table['signature']=table.added.str.split().map(lambda x:' '.join(sorted(x)))
        m=seen.merge(truth,on=['path','signature'],validate='one_to_one')
        assert len(truth)==len(m)==len(seen)
        assert np.allclose(m.rms_x,m.rms_y,atol=1.e-5)
        assert np.array_equal(m.hold_x<1,m.hold_y<1)
        print('band',band,'trials',len(d))
        for tag,v in [('all',d),('distinct',d.drop_duplicates(['control','ids']))]:
            passed=v[v.hold<1]
            a=passed.groupby('control').size().reindex(range(9),fill_value=0)
            print(tag,'passed',a.tolist(),'offset mean',a.iloc[1:].mean(),'as many or more',sum(a.iloc[1:]>=a.iloc[0]))
            print('minimum RMS',passed.groupby('control').rms.min().reindex(range(9)).round(4).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--collect',action='store_true')
    p.add_argument('--refit',action='store_true')
    args=p.parse_args()
    if args.collect or args.refit:
        a=paths()
        table,x=collect(a) if args.collect else [pd.read_csv(saved/('comparison-'+name+'.csv')) for name in ['hits','six']]
        q=refit(a,table,x)
    else:q=pd.read_csv(saved/'comparison-refit.csv')
    report(q)
