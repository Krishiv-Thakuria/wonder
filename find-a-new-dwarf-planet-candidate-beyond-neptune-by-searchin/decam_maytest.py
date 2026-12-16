"""Replay the 2019-template experiment and the associated 2014 positional check."""
from decam_mayfind import *
import decam_mayarc as model
def repeat(freeze):
    if freeze:
        shutil.copyfile(dest/'plan.csv',archive/'plan.csv')
        for day in ['56831','56814']:
            u=archive/day
            u.mkdir(exist_ok=True)
            for f in (dest/day).glob('*.csv.gz'):shutil.copyfile(f,u/f.name)
    model.run(False)
    g=solution()
    p=pd.read_csv(archive/'plan.csv')
    v=forecast_all(g,p)
    cols=['pra','pdec','minor','major']
    np.testing.assert_allclose(v[cols],p[cols],rtol=.0001,atol=.0001)
    for day in [56831,56814]:
        x=p[p.day==day]
        w=archive/str(day)
        d=pd.read_csv(w/'objects.csv.gz')
        y=d[(d.mjd-d.deltamjd<x.mjd.max()+.00002)&(d.mjd+d.deltamjd>x.mjd.min()-.00002)&(d.deltamjd<.5)]
        print('day',day,len(d),'short',len(y))
        if not len(y):continue
        a=pd.read_csv(w/'measure.csv.gz')
        assert set(a.objectid)==set(y.id) and len(a)==y.ndet.sum()
        z=offsets(a,x,g)
        print('observed',len(z),'within 4',sum(z.sigma<4))
        print(z.nsmallest(4,'sigma')[['expnum','objectid','mag_auto','sep','along','cross','sigma']].round(4).to_string(index=False))
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--freeze',action='store_true')
    repeat(arg.parse_args().freeze)
