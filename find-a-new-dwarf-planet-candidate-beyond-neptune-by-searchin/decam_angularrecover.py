"""Recover earlier positions of 2026 EZ132 and 2026 GO22 from compact groups."""
from decam_angulargraph import points,groups
from decam_angularcompare import work
from decam_angularapril import examine
from canfind_chain import *
import shutil
archive=Path('measurements')/'angular-recover'
targets=[(1010,1,'2026-EZ132'),(1007,2,'2026-GO22')]
def freeze():
    archive.mkdir(exist_ok=True)
    ex=all_visits()
    used=set()
    for i,k,name in targets:
        w=work/str(i)
        q=w/('match-'+name)/str(k)
        p=archive/str(i)
        names=['checks.csv','measure.csv.gz','pairs/measure.csv.gz']
        if i==1010:names+=['slow/plan.csv','slow/other.csv.gz','slow/measure.csv.gz']
        for d,f in [(q,'arc.csv'),(q,'new.csv'),(q,'state.csv')]+[(w,f) for f in names]+[(q,'forecast/'+f.name) for f in (q/'forecast').glob('*.csv*')]:
            if not (d/f).exists():continue
            (p/f).parent.mkdir(exist_ok=True,parents=True)
            shutil.copyfile(d/f,p/f)
            if f.endswith(('plan.csv','measure.csv.gz')):used.update(pd.read_csv(d/f).exposure)
    ex[ex.exposure.isin(used)].to_csv(archive/'visits.csv',index=False)
def verify(i,k,name,ex):
    w=archive/str(i)
    g=groups(pd.read_csv(w/'checks.csv'))
    m=points(w,ex)
    seed=m[m.objectid.isin(g[k])].copy()
    x=pd.read_csv(w/'new.csv')
    assert x.measid.is_unique and set(x.measid)==set(seed.measid)
    np.testing.assert_allclose(x.sort_values('mjd')[['ra','dec','mjd']],seed.sort_values('mjd')[['ra','dec','mjd']],rtol=0,atol=1.e-8)
    b=profile(seed,nr=485,nv=25)
    s=b[b.delta<9.]
    print(name,'seed only',len(seed),len(s),'range',np.round([s.r.min(),s.r.max(),s.H.min(),s.H.max()],3))
    if i==1010:
        import tempfile
        with tempfile.TemporaryDirectory() as directory:
            p=Path(directory)
            (p/'slow').mkdir()
            for f in (w/'slow').glob('*.csv*'):shutil.copyfile(f,p/'slow'/f.name)
            # The archived April search used a 470 by 25 grid.
            r=profile(seed,nr=470,nv=25)
            r[r.delta<9].to_csv(p/'slow'/'family-0.csv',index=False)
            test=examine(p,w,ex)
            assert test.iloc[test.joint.to_numpy().argmin()].id=='104470_10049'
    f,z,y=join(w,ex)
    earlier=z[z.code=='W84'].copy()
    later=z[z.code=='X05'].copy()
    assert len(earlier)==(39 if i==1010 else 15)
    assert negative(f.state[None])[0] and earlier.expnum.is_unique and earlier.measid.is_unique
    assert earlier.mjd.max()<later.mjd.min()
    a=ex.set_index('exposure').loc[earlier.exposure]
    np.testing.assert_allclose(earlier.mjd.to_numpy(),(a.mjd+a.exptime/172800.).to_numpy(),rtol=0,atol=1.e-8)
    u,_,rho=f.evaluate(f.state,f.t,f.obs)
    h=z.V.to_numpy()-5*np.log10(rho*norm(f.obs+u*rho[:,None]))
    print('all',len(z),'days',np.ptp(z.mjd.to_numpy()),'DECam nights',(earlier.mjd-.6).astype(int).nunique(),'H',np.nanmedian(h))
    plan=pd.read_csv(w/'forecast'/'plan.csv')
    print('plan',plan.night.nunique(),'visits',len(plan))
    if i==1010:
        # Conditional reverse check. Only the earlier detections enter this fit.
        r=s.iloc[0]
        fit=Fit(earlier.mjd,earlier.code,earlier.ra,earlier.dec,earlier.sig,epoch=r.epoch,limits=(55000.,62000.)).solve(r[statecols].to_numpy(float))
        err,sig=residual(fit,later)
        print('DECam only',fit.rms,'bound',negative(fit.state[None])[0],'predict',len(later),'max',max(err),'major',max(sig))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--freeze',action='store_true')
    if ap.parse_args().freeze:freeze()
    ex=pd.read_csv(archive/'visits.csv')
    for a in targets:verify(*a,ex)
