"""Recover 2026 GH24 across four earlier seasons. Test the later appearance separately."""
from canfind_chain import *
archive=Path('measurements')/'canfind-gh'
def freeze():
    w=folder/'identify'/'216417'
    archive.mkdir(exist_ok=True)
    for name in ['arc.csv','state.csv','new.csv']:
        shutil.copyfile(w/name,archive/name)
    p=archive/'forecast'
    p.mkdir(exist_ok=True)
    for f in (w/'forecast').glob('*.csv*'):
        shutil.copyfile(f,p/f.name)
    x=pd.read_csv(archive/'new.csv')
    g=pd.read_csv(p/'measure.csv.gz')
    plan=pd.read_csv(p/'plan.csv')
    ex=all_visits()
    exp=set(x.exposure)|set(g.exposure)|set(plan.exposure)
    ex[ex.exposure.isin(exp)].to_csv(archive/'visits.csv',index=False)
    h=pd.read_csv(folder/'isolated.csv')
    h[h.id==216417].to_csv(archive/'isolated.csv',index=False)
def verify():
    ex=pd.read_csv(archive/'visits.csv')
    f,z,y=join(archive,ex)
    assert len(z)==41 and f.rms<.063
    early=z[z.code=='W84'].copy()
    printed=z[z.code!='W84'].copy()
    assert len(early)==13 and early.measid.is_unique
    exp=ex.set_index('exposure').loc[early.exposure]
    np.testing.assert_allclose((exp.mjd+exp.exptime/172800.).to_numpy(),early.mjd,rtol=0,atol=2.e-8)
    print('individual detections')
    print(early[['measid','mjd','ra','dec','filter','mag_auto','magerr_auto','flags','err']].round(7).to_string(index=False))
    h=pd.read_csv(archive/'isolated.csv')
    h['code']='W84'
    print('isolated archive',set(h.name),residual(f,h)[0])
    a=early[early.year==2014].sort_values('mjd')
    grid=profile(a,nr=320,nv=21)
    r=grid.iloc[0]
    s=r[statecols].to_numpy(float)
    print('start from 2014 alone',len(a),'r',r.r,'rms',r.rms)
    # The association of the early observations was selected using the 2026 data.
    # This tests conditional consistency of the accepted linkage.
    g=Fit(early.mjd,early.code,early.ra,early.dec,early.sig,epoch=r.epoch,limits=(55000.,62000.)).solve(s)
    sep,sigma=residual(g,printed)
    print('prior years only',len(early),'rms',g.rms,'bound',negative(g.state[None])[0])
    print('predict later',len(printed),'range',min(sep),max(sep),'formal major',min(sigma),max(sigma))
    return f,z,y
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    verify()
