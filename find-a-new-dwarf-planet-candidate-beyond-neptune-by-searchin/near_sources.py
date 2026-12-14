"""Audit the non-705 observations of nearby-date hypotheses."""
from survivors import source,candidates
from sky import DATA,rows,lonlat,vec,norm,AS
from survivor_refs import score
from tracks import group_rows
import numpy as np,pandas as pd,argparse

def collect(tag):
    e,a,s,df,idx=source(tag)
    original=rows()
    found=[]
    for seed in candidates(tag):
        triplet=a.loc[seed,['i','j','k']].to_numpy(dtype=int)
        d=group_rows(df,idx,s.orig.values[triplet])
        d=np.r_[d,original[e[e.seed==seed].row.values]]
        # Group by site and label, including the additional measurements.
        key=','.join(map(str,sorted(d['line'].tolist())))
        for site in np.unique(d['code']):
            code=site.decode()
            b=d[d['code']==site]
            for label in np.unique(b['name']):
                m=b[b['name']==label]
                ra,dec=lonlat(vec(m['ra'],m['dec']).mean(axis=0))
                found.append(dict(seed=seed,key=key,name=label.decode().strip(),code=code,
                                  n=len(m),mjd=m['mjd'].mean(),ra=ra,dec=dec,
                                  motion=AS*norm(vec(m['ra'][0],m['dec'][0])-vec(m['ra'][-1],m['dec'][-1]))))
    f=pd.DataFrame(found)
    f.to_csv(DATA/tag/'sources.csv',index=False)
    print(tag,'orbits',f.seed.nunique(),'distinct measurement sets',f.key.nunique())
    print('site mixes',f.groupby('seed').code.apply(lambda x:','.join(sorted(x))).value_counts().head(20))
    return f

def run(tag,limit,priority=False):
    d=collect(tag)
    info=pd.read_csv(DATA/tag/'independent.csv')
    q=d[d.code!='705'].merge(info[['seed','q','inc','held','H']],on='seed')
    q['primary']=(q.q>25)&(q.inc<80)
    q=q.sort_values(['primary','held'],ascending=[False,True])
    q['loc']=['sky-%.6f-%+.6f'%(r.ra,r.dec) for r in q.itertuples()]
    if priority:
        # Include all low-perihelion and retrograde candidates with
        # particularly bright H proxies as a separate exploratory test.
        keep=(q.primary|(q.H<3.))
        refs=q[keep].drop_duplicates('loc')
    else:
        refs=q.drop_duplicates('loc')
    print('non-705 locations',len(refs),'orbits with at least one',q.seed.nunique(),flush=True)
    result=[]
    for r in refs.head(limit).itertuples():
        p=[r.ra,r.dec]
        try:
            v=score(r.loc,p)
            result.append(dict(loc=r.loc,**v))
            print(r.seed,r.name,r.code,round(v.get('score',np.nan),3),flush=True)
        except Exception as exc:
            print('failed',r.name,type(exc).__name__,flush=True)
            result.append(dict(loc=r.loc,score=np.nan))
        pd.DataFrame(result).to_csv(DATA/tag/'background.csv',index=False)
    if result:
        final=q.merge(pd.DataFrame(result),on='loc',how='left')
        final.to_csv(DATA/tag/'checks.csv',index=False)
        peak=final.groupby('seed').score.max()
        print('with scores',peak.count(),'at least one above four',(peak>4).sum(),
              'remaining',peak[~(peak>4)].index.tolist()[:40],flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['near_brief','near_pivot'])
    p.add_argument('--limit',type=int,default=100)
    p.add_argument('--priority',action='store_true')
    opt=p.parse_args()
    run(opt.tag,opt.limit,opt.priority)
