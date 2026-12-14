"""Measure the 2018 motion against a prediction that used only 2019–21."""
import argparse
import pandas as pd,numpy as np
from b1_archive import folder,model
from b1_orbit import solve,withhold,log
from b1_full import test
from decam_measure import measure
from sky import norm,vec,AS,basis
from survey_extension_checks import offsets


def motion(v):
    d=pd.read_csv('measurements/b1_extended.csv')
    y=v.assign(station='W84',year=2018)
    f=solve(d,model())
    print('four-season predictions',test(f,y))
    p=vec(y.pred_ra,y.pred_dec)
    q=vec(y.ra,y.dec)
    axes=basis(p[0])[:2]
    for tag,u in [('predicted',p),('measured',q)]:
        step=(u[1]-u[0])*AS
        print(tag,'east,north',np.round(axes@step,4),'length',norm(step))
    print('motion discrepancy',norm((p[1]-p[0])-(q[1]-q[0]))*AS)
    print('interval',np.ptp(y.mjd))
    data=pd.concat([d,y],ignore_index=True).sort_values('mjd').reset_index(drop=True)
    g=solve(data,f)
    log(g)
    z=withhold(data,g)
    folder.mkdir(exist_ok=True,parents=True)
    z[['mjd','ra','dec','id','year','residual','omitted','major']].to_csv(
        folder/'motion.csv',index=False,float_format='%.10f')


def controls():
    # Give synthetic paths the same celestial offset on both dates. Evaluate
    # the stellar template at each actual subpixel location, without recentering.
    d=pd.read_csv(folder/'archive.csv').rename(columns={'sigma':'sigmax'})
    shifts=offsets()
    values=[]
    for r in d[d.id.str.contains('180907_042122|180912_025508')].itertuples():
        path=folder/'chips'/(r.id+'.target.fits')
        f=measure(r,return_frame=True,filename=path)
        xy=f.pix(shifts)
        center=np.rint(xy).astype(int)
        raw=xy-center
        at=np.array([f.x,f.y])
        high=at-np.rint(at)
        delta=(raw-high)@np.linalg.inv(f.J)
        z=[]
        for (x,y),off in zip(center,delta):
            sample=f.cut(x,y)
            k=f.filter(f.raw(off))
            z.append((sample@k)/(norm(k)*f.sky))
        np.testing.assert_allclose(z[0],f.measure(np.zeros(2))[2],atol=1.e-5)
        values.append(z)
    v=np.asarray(values).T
    assert v.shape==(16385,2)
    keep=np.isfinite(v[1:]).all(axis=1)
    w=v[1:][keep]
    weaker=np.min(w,axis=1)>=np.min(v[0])
    print('fixed',v[0],'finite',len(w),'as strong marginal',np.sum(w>=v[0],axis=0),
          'both',sum(np.all(w>=v[0],axis=1)),'minimum',sum(weaker))
    pd.DataFrame(dict(east=shifts[:,0],north=shifts[:,1],first=v[:,0],second=v[:,1])).to_csv(
        folder/'motion-controls.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--pixels',action='store_true')
    a=p.parse_args()
    v=pd.read_csv(folder/'independent.csv' if a.pixels else 'measurements/b1_pair2018.csv')
    v=v[v.id.str.contains('180907_042122|180912_025508')].sort_values('mjd')
    assert len(v)==2
    motion(v)
    if a.pixels:controls()
