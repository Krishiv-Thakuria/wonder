"""Reconstruct DECam groups, rerun the two searches and test the exposures."""
from decam_colortest import *
from decam_chromatic import process
from decam_colorfour import direct
from pathlib import Path
import tempfile,shutil
archive=Path('measurements')/'chromatic'
def freeze(fields):
    archive.mkdir(exist_ok=True)
    a=plan().loc[fields]
    a.to_csv(archive/'plan.csv',index_label='field')
    ex=all_visits()
    used=set()
    for i,r in a.iterrows():
        w=work/f'{i:03d}'
        p=archive/w.name
        p.mkdir(exist_ok=True)
        shutil.copyfile(file(adql(r)),p/'raw.csv.gz')
        for key in ['four.json','stats.json','four.csv','hits.csv','measure.csv.gz','tests.csv','motions.csv']:
            if (w/key).exists():shutil.copyfile(w/key,p/key)
        dist=AS*norm(vec(ex.ra,ex.dec)-vec(r.ra,r.dec))/3600.
        used.update(ex.index[dist<3.25])
    ex.loc[sorted(used)].to_csv(archive/'visits.csv.gz',index=False)
def replay(full=True,extra=None):
    ex=pd.read_csv(archive/'visits.csv.gz')
    a=pd.read_csv(archive/'plan.csv').set_index('field')
    with tempfile.TemporaryDirectory() as directory:
        base=Path(directory)
        if full:
            lib=(pa.library(base),build(base))
            four=[(34,near(base)),(54,years.build(base))]
        for i,r in a.iterrows():
            p=archive/f'{i:03d}'
            w=base/p.name
            w.mkdir(exist_ok=True)
            b=pd.read_csv(p/'raw.csv.gz')
            expected=json.loads((p/'stats.json').read_text())
            if full:
                process(i,ex,lib,source=(r,b),dest=base)
                assert json.loads((w/'stats.json').read_text())==expected
                d=pd.read_csv(w/'positions.csv.gz')
                direct(d,i,four,region=r,dest=base)
                assert json.loads((w/'four.json').read_text())==json.loads((p/'four.json').read_text())
                if (p/'four.csv').exists():
                    y=pd.read_csv(w/'four.csv')
                    u=pd.read_csv(p/'four.csv')
                    assert list(y.ids)==list(u.ids)
                    np.testing.assert_allclose(y.rms,u.rms,atol=.002)
            else:
                d=select(b,ex)
                assert len(d)==expected['timed']
                d.to_csv(w/'positions.csv.gz',index=False)
            if extra is not None:extra(i,p,w,ex,full)
            if not (p/'measure.csv.gz').exists():continue
            for name in ['four.csv','measure.csv.gz']:shutil.copyfile(p/name,w/name)
            q,m=run(w,ex,False)
            for h,key,columns in [(q,'tests',['rms','p','worst','H']),(m,'motions',['actual','predicted','omitted'])]:
                v=pd.read_csv(p/(key+'.csv'))
                np.testing.assert_allclose(h[columns],v[columns],rtol=.002,atol=.004,equal_nan=True)
            print('individual results',len(q),'largest p',q.p.max(),'minimum worst displacement',min(q.worst),'minimum worst omission',min(q.omitted),flush=True)
            print(q.nsmallest(2,'H').round(4).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',nargs='+',type=int)
    p.add_argument('--fits-only',action='store_true')
    args=p.parse_args()
    if args.freeze:freeze(args.freeze)
    replay(not args.fits_only)
