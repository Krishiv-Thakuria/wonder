"""Replay independent observations of the R217 and R218 tracks."""
from decam_coloradd import *
from decam_colorlate import review
from pathlib import Path
import shutil
archive=Path('measurements')/'chromatic-follow'
labels=['union-4','union-0-1']
def freeze():
    archive.mkdir(exist_ok=True)
    ex=all_visits()
    keep=set()
    path=work/'004'/'extra-5'
    for f in path.glob('*.csv*'):shutil.copyfile(f,archive/f.name)
    for label in labels:
        u=work/label/'follow'
        p=archive/label
        p.mkdir(exist_ok=True)
        for f in u.glob('*.csv*'):shutil.copyfile(f,p/f.name)
        for f in u.glob('add-*/measure.csv.gz'):
            (p/f.parent.name).mkdir(exist_ok=True)
            shutil.copyfile(f,p/f.parent.name/f.name)
            keep.update(pd.read_csv(f).exposure)
        m=pd.read_csv(u/'measure.csv.gz')
        keep.update(m.exposure)
        for f in u.glob('plan-*.csv'):keep.update(pd.read_csv(f).exposure)
        for key in m.objectid.unique():
            a=work/'prior'/(key+'.csv')
            if not a.exists():continue
            d=pd.read_csv(a)
            d[['measid','body','jplra','jpldec']].to_csv(p/(key+'.csv'),index=False)
    ex[ex.exposure.isin(keep)].to_csv(archive/'visits.csv',index=False)
def verify():
    root=Path('measurements')
    y=review(archive)
    assert len(y)==10 and (y.deltamjd>10).all()
    ex=pd.read_csv(archive/'visits.csv')
    for label in labels:
        p=archive/label
        x=pd.read_csv(p/'four.csv')
        saved=root/'chromatic-rates'/('004' if label=='union-4' else '000')
        assert list(targets(saved).ids)==list(x.ids)
        m=pd.read_csv(p/'measure.csv.gz')
        for j,r in x.iterrows():
            u=forecast(p,j,ex)
            a=pd.read_csv(p/f'plan-{r.trial}.csv')
            q=u.set_index('expnum').loc[a.expnum]
            assert len(a)==a.night.nunique()==17
            np.testing.assert_allclose(a[['pra','pdec','sig']],q[['pra','pdec','sig']],atol=1.e-6)
            print('trial',r.trial,len(a),'other dates',len(pd.read_csv(p/f'deep-{r.trial}.csv.gz')),'rows')
            for key in r.ids.split():
                file=p/(key+'.csv')
                if not file.exists():continue
                b=m[m.objectid==key].merge(pd.read_csv(file),on='measid',validate='one_to_one')
                assert len(b)==sum(m.objectid==key)
                off=AS*norm(vec(b.ra,b.dec)-vec(b.jplra,b.jpldec))
                print('nominal',key,b.body.iat[0],len(b),'worst',max(off))
        if label=='union-0-1':
            d=m.merge(ex[['exposure','fwhm']].rename(columns={'fwhm':'seeing'}),on='exposure',validate='many_to_one')
            print('trial 14 individual width ratios', (d.fwhm/d.seeing).round(3).to_list())
        check(p,ex)
if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('--freeze',action='store_true')
    if arg.parse_args().freeze:freeze()
    verify()
