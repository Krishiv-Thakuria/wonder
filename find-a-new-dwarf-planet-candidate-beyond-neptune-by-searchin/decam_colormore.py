"""Replay the additional DECam fields, including omitted-visit tests on the fourth-night associations."""
import decam_colorreplay as replay_module
from decam_colorhits import setup
from decam_colorextra import *
import shutil
from pathlib import Path
archive=Path('measurements')/'chromatic-more'
def freeze(fields):
    replay_module.archive=archive
    replay_module.freeze(fields)
    for i in fields:
        w=work/f'{i:03d}'
        p=archive/w.name
        if (w/'follow'/'tests.csv').exists():
            d=p/'follow'
            d.mkdir(exist_ok=True)
            for k in ['measure.csv.gz','tests.csv','motions.csv','four.csv']:shutil.copyfile(w/'follow'/k,d/k)
        for t in w.glob('extra-*/plan.csv'):
            dest=p/t.parent.name
            dest.mkdir(exist_ok=True)
            for f in t.parent.glob('*.csv*'):shutil.copyfile(f,dest/f.name)
def verify(i,p,w,ex,full):
    if (p/'follow').exists():
        src=p/'follow'
        if full:
            z,d=setup(w)
            assert list(pd.read_csv(z/'four.csv').ids)==list(pd.read_csv(src/'four.csv').ids)
        else:
            z=w/'follow'
            z.mkdir()
            shutil.copyfile(src/'four.csv',z/'four.csv')
            shutil.copyfile(w/'positions.csv.gz',z/'positions.csv.gz')
        shutil.copyfile(src/'measure.csv.gz',z/'measure.csv.gz')
        q,m=run(z,ex,False)
        for h,key,c in [(q,'tests',['rms','p','H','omitted']),(m,'motions',['actual','predicted','omitted'])]:
            np.testing.assert_allclose(h[c],pd.read_csv(src/(key+'.csv'))[c],rtol=.002,atol=.004,equal_nan=True)
        print('fourth group tests',len(q),'maximum p',q.p.max(),'minimum worst omission',q.omitted.min())
    stats=[]
    allobs=[]
    for k in [p,p/'follow']:
        if not (k/'tests.csv').exists():continue
        a=pd.read_csv(k/'tests.csv')
        a['key']=pd.read_csv(k/'four.csv').ids.map(lambda v:' '.join(sorted(v.split())))
        stats.append(a)
        allobs.append(pd.read_csv(k/'measure.csv.gz'))
    if stats:
        t=pd.concat(stats).sort_values('H').drop_duplicates('key')
        y=t[t.H<5.5]
        obs=pd.concat(allobs)
        print('distinct sets',len(t),'IDs',obs.objectid.nunique(),'measurements',obs.measid.nunique(),
              'bright seeded sets',len(y),'max p',y.p.max(),'min worst miss',y.omitted.min())
        print(t.nsmallest(2,'omitted')[['trial','n','H','p','r','q','omitted','reverse']].round(4).to_string(index=False))
    for f in p.glob('extra-*/plan.csv'):
        trial=int(f.parent.name.split('-')[1])
        t=pd.read_csv(f)
        new=forecast(p,trial,ex).drop_duplicates('night').head(len(t))
        assert list(t.expnum)==list(new.expnum)
        np.testing.assert_allclose(new[['pra','pdec','sig']],t[['pra','pdec','sig']],rtol=1e-6,atol=.000001)
        rows=[]
        count=0
        for j in range(0,len(t),12):
            path=f.parent/f'meas-{j}.csv.gz'
            if not path.exists():continue
            batch=t.iloc[j:j+12]
            y=check(pd.read_csv(path),batch)
            rows.append(y)
            count+=len(batch)
        a=pd.concat(rows)
        print('trial',trial,'queried independent dates',count,'meas',len(a),'nearest',a.miss.min(),'minimum normalized',a.scaled.min())
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--freeze',type=int,nargs='+')
    parser.add_argument('--fits-only',action='store_true')
    args=parser.parse_args()
    replay_module.archive=archive
    if args.freeze:freeze(args.freeze)
    replay_module.replay(not args.fits_only,verify)
