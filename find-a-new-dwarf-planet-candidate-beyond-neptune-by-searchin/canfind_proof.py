"""Frozen replay from six pairs of CANFind rows through the additional-date tests."""
from canfind_solve import *
import shutil
archive=Path('measurements')/'canfind'
def freeze():
    archive.mkdir(exist_ok=True)
    ex=all_visits()
    needed=set()
    for key in ['cones-0','extra-47561','extra-152374']:
        w=folder/key
        p=archive/key
        p.mkdir(exist_ok=True)
        for g in ['measure.csv.gz','objects*.csv.gz','targets.csv','plan.csv']:
            for f in w.glob(g):shutil.copyfile(f,p/f.name)
        needed.update(pd.read_csv(w/'measure.csv.gz').exposure)
        if (w/'plan.csv').exists():needed.update(pd.read_csv(w/'plan.csv').exposure)
    ex[ex.exposure.isin(needed)].to_csv(archive/'visits.csv',index=False)
    a=pd.read_csv(folder/'isolated.csv')
    a[a.id.isin([i for pair in pairs for i in pair])].to_csv(archive/'historical.csv',index=False)
def replay():
    ex=pd.read_csv(archive/'visits.csv')
    m=measurements(archive/'cones-0',ex)
    report(m)
    for a,b in pairs[:1]+pairs[2:3]:
        x=m[m.track.isin([a,b])]
        w=archive/f'extra-{a}'
        y=profile(x)
        s=y[y.delta<9]
        t=plan(ex,x,s)
        saved=pd.read_csv(w/'plan.csv')
        assert list(t.expnum)==list(saved.expnum)
        np.testing.assert_allclose(t[['pra','pdec','radius']],saved[['pra','pdec','radius']],rtol=1e-5,atol=.001)
        print(a,'other nights',t.night.nunique(),'exposures',len(t))
        obs=pd.read_csv(w/'measure.csv.gz')
        cones=pd.concat([pd.read_csv(p) for p in w.glob('objects-*.csv.gz')])
        assert set(obs.objectid)==set(cones.id)
        assert set(obs.exposure)<=set(t.exposure)
        assert not (set(t.night)&set((x.mjd-.6).astype(int)))
        z,y,f=follow(a,b,m,ex,w)
        if a==47561:
            assert len(z)==12 and z.measid.is_unique and negative(f.state[None])[0]
            test=z[z.track.isna()]
            assert len(test)==6 and (test.nom<1.).all()
            r=norm(f.state[:3])
            rho=f.evaluate(f.state,f.t,f.obs)[2]
            H=z.V.to_numpy()-5.*np.log10(r*rho)
            print('median estimated H',np.median(H),'range',H.min(),H.max())
            print('diameter km by albedo at estimated H',[(p,round(1329./np.sqrt(p)*10**(-np.median(H)/5))) for p in [.02,.04,.08,.15]])
            print('albedo needed for 400 km',(1329/400*10**(-np.median(H)/5))**2)
            h=pd.read_csv(archive/'historical.csv')
            h=h[h.id==b]
            pred=f.predict(h.mjd.to_numpy(),'W84')[0]
            print('overlapping MPC observations',h.name.unique(),AS*norm(vec(*pred.T)-vec(h.ra,h.dec)))
            print('omitted-night predictions including the 27-day endpoint')
            night=(z.mjd-.6).astype(int)
            for k,t in z.groupby(night):
                train=z[night!=k]
                g=Fit(train.mjd,'W84',train.ra,train.dec,train.sig,epoch=f.epoch,limits=(56715.,56746.)).solve(f.state)
                pred=g.predict(t.mjd.to_numpy(),'W84')[0]
                sep=AS*norm(vec(*pred.T)-vec(t.ra,t.dec))
                print(k,len(t),round(max(sep),4),bool(negative(g.state[None])[0]),flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--freeze',action='store_true')
    if parser.parse_args().freeze:freeze()
    replay()
