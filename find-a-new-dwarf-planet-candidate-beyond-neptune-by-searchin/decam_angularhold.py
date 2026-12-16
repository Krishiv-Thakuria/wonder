"""Refit the three-group orbits and replay unused-night tests with physical nights."""
from decam_angularpredict import *
from decam_colorextra import cols
from pathlib import Path
import shutil
archive=Path('measurements')/'angular-hold'
fields=[1002,1005,1007]
def freeze():
    ex=all_visits()
    used=set()
    for i in fields:
        src=work/str(i)/'predictions'
        dst=archive/str(i)/'predictions'
        dst.mkdir(exist_ok=True,parents=True)
        for name in ['four.csv','measure.csv.gz']:
            shutil.copyfile(src/name,dst/name)
        used.update(pd.read_csv(src/'measure.csv.gz').exposure)
        for f in src.glob('objects-*.csv.gz'):
            name='plan-'+f.name.split('-')[1].split('.')[0]+'.csv'
            shutil.copyfile(f,dst/f.name)
            shutil.copyfile(src/name,dst/name)
            used.update(pd.read_csv(src/name).exposure)
    ex[ex.exposure.isin(used)].to_csv(archive/'exposures.csv',index=False)
def verify(i,ex):
    w=archive/str(i)
    p=w/'predictions'
    m=timed(pd.read_csv(p/'measure.csv.gz'),ex)
    d=pd.read_csv(p/'four.csv')
    t=audit(w)
    checks=[]
    for j,r in d.iterrows():
        if r.trial not in set(t.trial):continue
        x=m[m.objectid.isin(r.ids.split())].copy()
        assert len(x)==r.n and x.expnum.is_unique and x.measid.is_unique
        dates=x.groupby('objectid').mjd.mean().sort_values().to_numpy()
        fit=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=r.epoch,limits=(55300.,59200.)).solve(r[cols].to_numpy(float))
        y=pd.read_csv(p/f'plan-{r.trial}.csv')
        visit=ex.set_index('exposure').loc[y.exposure]
        np.testing.assert_allclose(y.mid,visit.mjd+visit.exptime/172800.,rtol=0,atol=1.e-8)
        z,c,_=fit.predict(y.mid.to_numpy(),'W84')
        discrepancy=AS*norm(vec(*z.T)-vec(y.pra,y.pdec))
        assert max(discrepancy)<.02
        np.testing.assert_allclose(y.sig,np.sqrt(np.linalg.eigvalsh(c)[:,1]),rtol=.005,atol=.001)
        b=y[~(y.mid-.6).astype(int).isin((x.mjd-.6).astype(int))]
        checks.append(dict(field=i,trial=r.trial,n=len(x),gaps=np.diff(dates).min(),span=np.ptp(dates),
          deep=sum(b.limitV>x.V.median()+.3),rms=fit.rms,diff=max(discrepancy),H=r.H,r=r.r,dV=r.dV))
    out=t.merge(pd.DataFrame(checks),on='trial',suffixes=('_tests','_fit'))
    return out
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    if ap.parse_args().freeze:freeze()
    ex=pd.read_csv(archive/'exposures.csv')
    a=pd.concat([verify(i,ex) for i in fields])
    print('orbits',len(a),'tests',a.n_tests.sum(),'deeper',a.deep.sum(),'distinct trial nights',a.nights.sum())
    print(a[['gaps','span','rms','diff','H','r','dV','best','closest']].agg(['min','max']).to_string())
    print(a.nsmallest(4,'best').round(4).to_string(index=False))
