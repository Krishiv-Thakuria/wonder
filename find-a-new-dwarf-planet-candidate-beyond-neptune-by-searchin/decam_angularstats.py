"""Replay paired motions and diagnose two apparent 140 au paths."""
from decam_angularids import *
from decam_angularcheck import assess
from decam_angulararc import solution,local
from pathlib import Path
from orbit import Fit
import tempfile,shutil
archive=Path('measurements')/'angular-pairs'
fields=[1002,1003,1006,1007]
slow={1003:[['88532_17891','88532_18998'],['89556_10742','89556_12246']],1006:[['100084_4603','100084_10143']]}
def freeze():
    archive.mkdir(exist_ok=True)
    used=set()
    ex=all_visits()
    for i in fields:
        w=work/str(i)
        d=archive/str(i)
        d.mkdir(exist_ok=True)
        names=['raw.csv.gz','measure.csv.gz','targets.csv']
        if i!=1007:names.extend(['pairs.csv','pairs/measure.csv.gz'])
        if i in [1002,1007]:names.append('orbits.csv')
        if i in slow:names.extend(['slow/plan.csv','slow/other.csv.gz','slow/objects.csv.gz'])
        for name in names:
            f=d/name
            f.parent.mkdir(exist_ok=True)
            shutil.copyfile(w/name,f)
            if 'measure.csv.gz' in name or 'plan.csv' in name:
                used.update(pd.read_csv(f).exposure)
    ex[ex.exposure.isin(used)].to_csv(archive/'visits.csv',index=False)
def testslow(i,w,ex):
    plan=pd.read_csv(w/'slow'/'plan.csv')
    source=pd.read_csv(w/'slow'/'other.csv.gz')
    print('independent tests',len(plan),'catalog entries',len(source))
    for j,ids in enumerate(slow[i]):
        y,s=solution(w,ids,ex)
        assert y.expnum.is_unique
        t=plan[plan.pair==j]
        assert not set(t.night)&set((y.mjd-.6).astype(int))
        r=local(y,s,ex).set_index('expnum').loc[t.expnum]
        np.testing.assert_allclose(t[['pra','pdec','radius']],r[['pra','pdec','radius']],atol=1.e-6)
        print('tested',ids,len(t),'exposures','width ratios',np.round(y.fwhm.to_numpy()/ex.set_index('exposure').loc[y.exposure,'fwhm'].to_numpy(),3))
def testfast(w,ex,a):
    names=['119348_3127','119348_3141']
    x=pd.read_csv(w/'measure.csv.gz')
    m=timed(x[x.objectid.isin(names)],ex)
    q=a[a.id.isin(names)]
    assert len(q)==2 and set(q.name)=={'2015 HP198'} and max(q.worst)<.33
    r=pd.read_csv(w/'orbits.csv')
    v=vec(m.ra,m.dec)
    print('actual',len(m),np.ptp(m.mjd.to_numpy())*24,'hours',AS*norm(v[-1]-v[0]),'arcsec')
    for j in [38,40]:
        b=r[r.trial==j].iloc[0]
        f=Fit(m.mjd,'W84',m.ra,m.dec,m.sig,epoch=b.epoch)
        u=f.evaluate(b[statecols].to_numpy(float),f.t,f.obs)[0]
        print('trial',j,'r',b.r,'H',b.H,'predicted displacement',AS*norm(u[-1]-u[0]),'max error',max(AS*norm(u-v)))
def replay():
    ex=pd.read_csv(archive/'visits.csv')
    c=Catalog()
    with tempfile.TemporaryDirectory() as tmp:
        for i in fields:
            w=Path(tmp)/str(i)
            shutil.copytree(archive/str(i),w)
            a=rates(pd.read_csv(w/'raw.csv.gz'))
            a.to_csv(w/'rates.csv.gz',index=False)
            if i!=1007:
                q=candidates(a)
                ref=pd.read_csv(w/'pairs.csv')
                assert set(zip(q['first'],q.second))==set(zip(ref['first'],ref.second))
                verify(w,ex,c)
            if i in [1002,1007]:
                before=pd.read_csv(w/'orbits.csv').sort_values('ids')
                triples(a,w)
                assess(w,ex)
                after=pd.read_csv(w/'orbits.csv').sort_values('ids')
                assert list(before.ids)==list(after.ids)
                np.testing.assert_allclose(before[['r','H','p']],after[['r','H','p']],rtol=.001,atol=.001)
            known=inspect(w,ex,c)
            if i in slow:testslow(i,w,ex)
            if i==1007:testfast(w,ex,known)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    replay()
