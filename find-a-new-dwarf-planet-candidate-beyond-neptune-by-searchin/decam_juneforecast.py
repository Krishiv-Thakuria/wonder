"""W84 2015 predictions from eleven NSC centroids and two independently measured positions."""
from decam_junedipole import *
from sky import unit
import shutil
packet=Path('measurements/june-dipole')

def freeze():
    packet.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(folder.parent/'add'/'motion.csv',packet/'may.csv')
    for name in ['forecast.csv','g5.csv','full-452575.fits','full-452593.fits']:
        shutil.copyfile(folder/name,packet/name)

def replay(p=packet):
    x,f,q=position(p)
    assert len(x)==13 and f.rms<.16
    d=pd.read_csv(p/'g5.csv')
    assert len(d)==3 and (d.name=='G5sd1ur').all() and (d.code=='W84').all()
    assert np.max(abs(d.mjd.to_numpy()[:2]-x.mjd.to_numpy()[-2:]))<.00001
    gap=AS*norm(vec(d.ra[:2],d.dec[:2])-vec(x.ra[-2:],x.dec[-2:]))
    assert max(gap)<.24
    print('same images ITF',gap)
    t=d.mjd.to_numpy()[-1:]
    pred,c,_=f.predict(t,'W84')
    miss=AS*norm(vec(*pred.T)-vec(d.ra.iloc[-1],d.dec.iloc[-1]))
    print('other night',miss,'major',np.sqrt(np.linalg.eigvalsh(c)[:,1]))
    # The unconstrained minimum may be hyperbolic. Forecast only with bound states.
    print('unconstrained eccentricity',elements(f.state)['e'])
    s=profile(x,nr=3852,nv=47)
    s=s[s.delta<9].copy()
    t=np.r_[q.mid.to_numpy(),t]
    u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iat[0],observer(t,'W84'))[0]
    center=unit(u.mean(axis=0))
    radius=AS*norm(u-center).max(axis=0)
    ra,dec=lonlat(center)
    o=q[['expnum','mid','exposure']].copy()
    o['ra'],o['dec'],o['radius']=ra[:-1],dec[:-1],radius[:-1]
    o=o[~o.expnum.isin(x.expnum)]
    test=AS*norm(u[:,-1]-vec(d.ra.iloc[-1],d.dec.iloc[-1]))
    print('grid',len(s),'H',s.H.min(),s.H.max(),'next night',min(test),max(test))
    print(o[['expnum','mid','ra','dec','radius']].round(7).to_string(index=False))
    assert o.iloc[0].expnum==452584 and o.iloc[0].radius<.05 and test.max()<.8
    if '--freeze' in sys.argv:
        o.to_csv(p/'test.csv',index=False)
        x.iloc[-2:].dropna(axis=1).to_csv(p/'centroids.csv',index=False)
    else:
        v=pd.read_csv(p/'test.csv')
        assert (v.expnum.to_numpy()==o.expnum.to_numpy()).all()
        assert max(AS*norm(vec(v.ra,v.dec)-vec(o.ra,o.dec)))<.002
    return x,s,o
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    replay()
