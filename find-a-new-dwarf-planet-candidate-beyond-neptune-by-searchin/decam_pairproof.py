"""Reproduce adjacent-night coincidences, check JPL positions and test the lowest omission error."""
import decam_sparseproof as sp
from decam_nightpair import *
from decam_nightspeed import motion
from decam_sparsereview import review
from pathlib import Path
import shutil
archive=Path('measurements')/'chromatic-pairs'
fields=[31,34,35,37]
def freeze():
    sp.archive=archive
    sp.freeze(fields)
    d=work/'sparse'
    shutil.copyfile(d/'037'/'check'/'measure.csv.gz',archive/'037'/'nearby.csv.gz')
    for sub,k in [('follow',3),('follow',5),('',10)]:
        target=Path('031')/sub/f'independent-{k}'
        shutil.copytree(d/target,archive/target,dirs_exist_ok=True)
    keys=['97585_10947','97585_11122']+pairs[0]+pairs[2]
    q=pd.concat([pd.read_csv(work/'prior'/(k+'.csv')) for k in keys])
    q[['measid','objectid','mjd','ra','dec','body','jplra','jpldec']].to_csv(archive/'predicted.csv',index=False)
def note():
    ex=pd.read_csv(archive/'visits.csv.gz')
    q=pd.read_csv(archive/'predicted.csv')
    extra=timed(pd.read_csv(archive/'037'/'nearby.csv.gz'),ex)
    motion(extra)
    x=pd.concat([timed(pd.read_csv(archive/f'{i:03d}'/'follow'/'measure.csv.gz'),ex) for i in [35,37]]+[extra]).drop_duplicates('measid').set_index('measid')
    np.testing.assert_allclose(x.loc[q.measid,['ra','dec','mjd']],q[['ra','dec','mjd']],rtol=0,atol=1e-8)
    q['err']=AS*norm(vec(q.ra,q.dec)-vec(q.jplra,q.jpldec))
    print(q.groupby(['body','objectid']).err.agg(['max','size']))
    known=set(q[q.err<1.5].objectid)
    others=[]
    for i in fields:
        p=archive/f'{i:03d}'
        for j in [p,p/'follow']:
            if not (j/'four.csv').exists():continue
            a=pd.read_csv(j/'four.csv')
            z=pd.read_csv(j/'tests.csv')
            z['key']=a.ids.map(lambda s:' '.join(sorted(s.split())))
            z['identified']=z.key.map(lambda s:bool(known&set(s.split())))
            print(i,j.name,len(a),'with known group',z.identified.sum(),'distinct',z.key.nunique(),flush=True)
            if i==35:
                for pair in pairs:
                    print(pair,sum(set(pair)<=set(s.split()) for s in a.ids))
            others.append(z.assign(field=i,stage=j.name))
    y=pd.concat(others).sort_values('H').drop_duplicates('key')
    print('contaminated sets',sum(y.identified),'of',len(y))
    print('remaining p>0.01 and H<5.5',y[~y.identified&(y.p>.01)&(y.H<5.5)][['field','stage','trial','H','p','q','r','omitted','worst']].round(4).to_string(index=False))
    for sub,k in [('follow',3),('follow',5),('',10)]:
        print('trial',k)
        review(archive/'031'/sub,k,ex)
def follow():
    import decam_sparsepredict as s
    s.tracks=lambda: [(31,s.folder/'031'/'follow',j) for j in (3,5)]+[(31,s.folder/'031',10)]
    s.live()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--stats',action='store_true')
    a=p.parse_args()
    sp.archive=archive
    if a.freeze:freeze()
    if not a.stats:sp.replay()
    sp.stats()
    note()
