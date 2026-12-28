"""Small regression tests on synthetic data. No telescope files are read."""
import unittest
import numpy as np
import pandas as pd
from doublet import scores
from ground import visits
from modulation import fit
from phasecheck import decide
from remeasure import measure


class Pixels:
    def world_to_pixel_values(self,x,y):
        return x,y


def points(x,y):
    return pd.DataFrame(dict(ra=x,dec=y))


class ImageChecks(unittest.TestCase):
    def setUp(self):
        self.noise=np.random.default_rng(795).normal(0,1,(80,80))
        self.y,self.x=np.indices(self.noise.shape)

    def test_negative_position_cannot_wrap_around(self):
        # A star at x=60 would appear again at x=-20 with unchecked slices.
        img=self.noise.copy()
        img[40,60]+=5000
        measured=measure(img,Pixels(),points([-20,60,4,75,60,60],[40,40,40,40,-40,79]),2.5)
        self.assertTrue(measured.loc[1,"snr"]>50)
        self.assertTrue(measured.drop(1).isna().all().all())

    def test_known_ratio_and_centroid(self):
        profile=500*np.exp(-((self.x-40.16)**2+(self.y-39.81)**2)/2)
        rows=[]
        for amp,sky in [(1,50),(2,900)]:
            obs=measure(self.noise+amp*profile+sky,Pixels(),points([40.16],[39.81]),3.5)
            self.assertTrue(abs(obs.dx.iloc[0])<.02 and abs(obs.dy.iloc[0])<.02)
            rows.append(obs.raw.iloc[0])
        self.assertAlmostEqual(10**(-.4*(rows[1]-rows[0])),2,places=2)

    def test_invalid_pixel(self):
        img=self.noise.copy()
        img[40,40]=np.nan
        self.assertTrue(measure(img,Pixels(),points([40],[40]),2.5).isna().all().all())


class TimingChecks(unittest.TestCase):
    def test_reference_offset_invariance(self):
        rng=np.random.default_rng(126)
        t=rng.uniform(0,100,90)
        ref=np.where(rng.random(len(t))>.4,"a","b")
        signal=.17*np.sin(2*np.pi*t/3.15+.47)
        d=pd.DataFrame(dict(t=t,ref=ref,flux=signal+np.where(ref=="a",100.,-200.)))
        model=fit(d,3.15)
        self.assertAlmostEqual(model["amp"],.17,places=10)
        self.assertAlmostEqual(model["power"],1.,places=10)

    def test_visit_grouping_preserves_negative_flux(self):
        d=pd.DataFrame(dict(t=[1,1.01,1.02,1.03,1.1,1.11,1.12],camera="bA",
                            reference_id=["a","a","b","b","a","a","c"],source_id=77,
                            flux_mjy=[-1,0,1,1,2,2,5],flux_err_mjy=1,image=list("abcdefg")))
        v=visits(d)
        np.testing.assert_allclose(v.flux,[-.5,1.,2.])
        np.testing.assert_array_equal(v.exposures,[2,2,2])

    def test_doublet_and_two_hour_gap(self):
        x=np.zeros(140)
        x[47:55]=-7.
        x[85:93]=-5.
        self.assertEqual(scores(x,[19])[0][70],5.)
        x[57:61]=np.nan
        self.assertTrue(np.isnan(scores(x,[19])[0][70]))

    def test_frozen_rule_boundaries(self):
        d=pd.DataFrame(dict(year=[2019,2023,2025],high=6,low=6,
                            diff=[.47,.05,.23],winning=[36,32,30]))
        self.assertEqual(decide(d),"pass")
        self.assertEqual(decide(d.assign(winning=29)),"fail")
        self.assertEqual(decide(d.assign(low=4)),"incomplete")
        self.assertEqual(decide(d.assign(diff=[.4,-.12,.23])),"fail")
        self.assertEqual(decide(d.assign(diff=[.18,.03,.25])),"fail")


if __name__=="__main__":
    unittest.main(verbosity=2)
