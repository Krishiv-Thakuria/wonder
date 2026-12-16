"""Replay the 2019 single-filter selection, associations, and independent forecast."""
from decam_angularprior import cases,work,compare
from decam_angularsolve import *
from canfind_chain import residual,negative,join
from canfind_forecast import predict_more
from pathlib import Path
from orbit import Fit
import shutil
archive=Path('measurements')/'angular-1003'
def freeze():
    w=work/'1003'
    archive.mkdir(exist_ok=True)
    for name in ['raw.csv.gz','measure.csv.gz','targets.csv','pairs.csv']:
        shutil.copyfile(w/name,archive/name)
    ids=set(pd.read_csv(w/'measure.csv.gz').exposure)
    for name,k,keys in cases:
        p=w/'known'/str(k)
        d=archive/str(k)
        d.mkdir(exist_ok=True)
        for key in ['new.csv','arc.csv','state.csv']:
            shutil.copyfile(p/key,d/key)
        if k in (1,2):
            (d/'forecast').mkdir(exist_ok=True)
            for f in (p/'forecast').glob('*.csv*'):shutil.copyfile(f,d/'forecast'/f.name)
            ids.update(pd.read_csv(d/'forecast'/'measure.csv.gz').exposure)
            ids.update(pd.read_csv(d/'forecast'/'plan.csv').exposure)
    ex=all_visits()
    ex[ex.exposure.isin(ids)].to_csv(archive/'visits.csv',index=False)
def run():
    ex=pd.read_csv(archive/'visits.csv')
    raw=pd.read_csv(archive/'raw.csv.gz')
    a=rates(raw)
    b=normal(a)
    selected=b[(b.sig>3.2)&(b.ndet>=3)].sort_values('sig',ascending=False)
    assert set(selected.id)==set(pd.read_csv(archive/'targets.csv').id)
    q=candidates(a)
    ref=pd.read_csv(archive/'pairs.csv')
    assert set(zip(q['first'],q.second))==set(zip(ref['first'],ref.second))
    print('catalog',len(a),'selected',len(selected),'pairs',len(q))
    print(q.sort_values('weak',ascending=False).round(4).to_string(index=False))
    obs=pd.read_csv(archive/'measure.csv.gz')
    m=timed(obs[obs.exposure.isin(ex.exposure)],ex)
    for name,k,ids in cases:
        w=archive/str(k)
        x=m[m.objectid.isin(ids)]
        old,g,z=compare(w)
        assert set(z.measid)==set(x.measid) and x.measid.is_unique
        np.testing.assert_allclose(x.sort_values('mjd')[['mjd','ra','dec']],z.sort_values('mjd')[['mjd','ra','dec']],rtol=0,atol=1.e-8)
        print('filters',x['filter'].value_counts().to_dict())
        if k==3:continue
        assert negative(g.state[None])[0] and z.extra.all()
        b=pd.read_csv(w/'arc.csv',dtype={'code':str}).assign(sig=.16)
        p=w/'forecast'
        y=timed(pd.read_csv(p/'measure.csv.gz'),ex).assign(code='W84')
        assert y.measid.is_unique and not set(y.measid)&set(z.measid)
        pred=pd.read_csv(p/'plan.csv')
        recalc=predict_more(w,ex).set_index('expnum')
        check=recalc.loc[pred.expnum]
        print('recomputed',len(check),'selected visits from',len(recalc),'eligible in saved subset')
        np.testing.assert_allclose(check[['pra','pdec','sigma']],pred[['pra','pdec','sigma']],atol=1.e-5,rtol=1.e-6)
        if k==2:
            f,j,y=join(w,ex)
            assert len(j)==34 and j[j.code=='W84'].expnum.is_unique
            assert negative(f.state[None])[0]
            print('additional selected',y[y.use].shape[0],'of',len(y))
            print('median approximate H',j.V.median()-10*np.log10(elements(f.state)['r']))
            continue
        err,sig=residual(g,y)
        print('new nights',pred.night.nunique(),'tested exposures',len(pred),'dt from mean',y.mjd.mean()-z.mjd.mean())
        print('additional',len(y),'separation',err,'major',sig)
        assert max(err)<.7 and set(y.objectid)=={'89044_11691'}
        j=pd.concat([b,z,y],ignore_index=True)
        f=Fit(j.mjd,j.code,j.ra,j.dec,j.sig,epoch=g.epoch,limits=(55000.,62000.)).solve(g.state)
        print('final',len(j),'span',np.ptp(j.mjd.to_numpy()),'RMS',f.rms,'max',max(norm(f.res)),'elements',elements(f.state))
        assert negative(f.state[None])[0]
        j['night']=(j.mjd-.6).astype(int)
        for night,d in j[j.code=='W84'].groupby('night'):
            train=j[j.night!=night]
            h=Fit(train.mjd,train.code,train.ra,train.dec,train.sig,epoch=g.epoch,limits=(55000.,62000.)).solve(f.state)
            print('omit',night,len(d),'worst',max(residual(h,d)[0]),flush=True)
        pos,_,rho=f.evaluate(f.state,f.t,f.obs)
        H=j.V.to_numpy()-5*np.log10(rho*norm(f.obs+pos*rho[:,None]))
        print('median H',np.nanmedian(H))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    run()
