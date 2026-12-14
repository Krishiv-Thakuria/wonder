"""Check ALeRCE's matching of these alert IDs to Solar System bodies."""
import argparse,re,time,gzip
from io import BytesIO
from pathlib import Path
import numpy as np,pandas as pd
from ztf_sparse import base
from ztf_catalog import query,path

saved=Path('measurements')


def associations(ids):
    assert len(ids)<=200 and all(re.fullmatch('ZTF[0-9]{2}[a-z]{7}',s) for s in ids)
    terms=','.join("'"+s+"'" for s in ids)
    sql=f'SELECT oid,candid,ssdistnr,ssmagnr,ssnamenr FROM ztf.ss_ztf WHERE oid IN ({terms})'
    p=path(sql)
    if not p.exists():
        raw=query(sql,2500)
        if not raw.startswith(b'oid,candid,ssdistnr'):raise ValueError(raw[:250])
        p.write_bytes(gzip.compress(raw))
    return pd.read_csv(p,dtype={'ssnamenr':str})


def check(z,a,t):
    q=z.merge(a.rename(columns={'oid':'id'}),on=['id','candid'],how='left').set_index('id')
    q['close']=q.ssdistnr.between(0,1.5)&q.ssnamenr.notna()&(q.ssnamenr!='null')
    print('position matches',q.close.sum(),'out of',len(q))
    tests=[]
    for r in t.itertuples():
        g=q.loc[r.ids.split()]
        n=int(sum(g.close))
        names=g[g.close].ssnamenr.unique()
        tests.append(dict(trial=r.trial,matched=n,objects=len(names),rms=r.rms,
                          ids=' '.join(sorted(r.ids.split()))))
        if r.rms<.30:
            print(r.trial,'matched',n,'objects',names.tolist())
            print(g[['ssnamenr','ssdistnr','ssmagnr','V','close']].round(4).to_string())
    df=pd.DataFrame(tests)
    print('distinct',len(df.drop_duplicates('ids')),'mixed IDs',sum(df.drop_duplicates('ids').objects>=2))
    return df


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--tile',type=int,default=1)
    args=p.parse_args()
    w=base/f'{args.tile:03d}' if args.live else saved
    prefix='' if args.live else 'sparse-'
    z=pd.read_csv(w/(prefix+'photometry.csv'))
    r=pd.read_csv(w/(prefix+'refit.csv'))
    if args.live:
        s=associations(sorted(z.id))
        s.to_csv(w/'solar.csv',index=False)
    else:s=pd.read_csv(w/'sparse-solar.csv',dtype={'ssnamenr':str})
    check(z,s,r)
