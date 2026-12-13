"""Numerical checks. Run after fetch.py and validate.py."""
import unittest
import numpy as np
from sky import DATA, SYSTEM, vec, lonlat, norm, observer, tdb, AS, unit, drift
from known import Catalog
from orbit import Fit
from pixels import project, unproject

class TestOrbit(unittest.TestCase):
    def test_angles(self):
        rd=np.array([[359.99998,1.0],[.001,1.01],[359.99999,.98]])
        xy=project(rd,(.0001,1.0))
        back=unproject(xy,(.0001,1.0))
        self.assertLess(np.max(norm(vec(*back.T)-vec(*rd.T)))*AS,1e-7)
    def test_drift(self):
        r=64.
        n=np.sqrt(SYSTEM/r**3)
        t=np.array([-7000.,0.,3000.,5000.])
        v=drift(np.array([r,0,0,0,n*r,0]),t)
        np.testing.assert_allclose(v, r*np.column_stack([np.cos(n*t),np.sin(n*t),0*t]),atol=1.e-11)
    def test_horizons(self):
        # JPL Horizons 2026-12-13. X05 astrometric ICRF, quantities=1,
        # extra_prec=YES, TLIST=2460875.666667 and 2461041.666667 UTC.
        c=Catalog()
        for name,t,a,b in [('2017 HT119',60875.166667,251.520449429,-31.987296870),
                            ('2022 TW58',61041.166667,125.440639633,-17.599930052)]:
            k,sep=c.near(t,'X05',a,b,n=1)[0]
            self.assertIn(name,k)
            self.assertLess(sep,2.)
    def test_jacobian(self):
        t=np.array([57546.385,60847.148,61199.16])
        f=Fit(t,['T14','X05','X05'],[243,248,249],[-8,-14,-15],.1,60860)
        state=np.load(DATA/'joint.npz')['state']
        u,j,r=f.evaluate(state,f.t,f.obs)
        # Combined position and velocity perturbation probes light-time terms.
        h=np.array([1.,-2.,1.,-.0004,.0002,.0005])*1.e-5
        p=f.evaluate(state+h,f.t,f.obs)[0]
        m=f.evaluate(state-h,f.t,f.obs)[0]
        np.testing.assert_allclose((p-m)*AS/2,(j@h)*AS,atol=1.e-6,rtol=3.e-6)

if __name__=='__main__': unittest.main()
