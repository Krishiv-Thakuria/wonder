"""Offline regression tests. Run with python -m unittest test_radio."""
from types import SimpleNamespace
import unittest

import numpy as np
import pandas as pd
from radio_beams import nearest
from radio_null import peak_span
from radio_pointing import distance
from radio_repeat import pairs
from radio_search import FIG, LIGHT, score


def table(name):
    return pd.read_csv(FIG/(name+'.csv'))


class Filters(unittest.TestCase):
    def test_nearest_other_beam(self):
        rng=np.random.default_rng(829)
        for n in [1,2,5,21,71,350]:
            for distinct in [1,2,7]:
                beam=rng.integers(distinct,size=n)
                hz=rng.integers(50,size=n).astype(float)
                want=[np.min(abs(hz[k]-hz[beam!=beam[k]]),initial=np.inf) for k in range(n)]
                np.testing.assert_array_equal(nearest(hz,beam),want)

    def test_doppler_and_veto(self):
        # Receding at 30 km/s with positive acceleration means a lower
        # observed frequency and a negative slope.
        origin=1e9
        r=SimpleNamespace(rv_ms=30000.,accel=.03,drift_per_GHz=-.03e9/LIGHT,
                          mjd=61000.,utc='2025-11-21',scan=1,beams=64,df=1.6e-6)
        observed=origin*(1.-30000./LIGHT)
        steps=np.array([-20,20,-20,-20,0])
        b=pd.DataFrame(dict(beam=[0,0,0,0,4],mjd=r.mjd,step=steps,slope=steps*.005,
                 hz=observed+np.array([0,20,40,44,41]),snr=15.))
        z=score(b,r)
        self.assertAlmostEqual(z.rest_hz.iloc[0],origin,places=4)
        self.assertEqual(z.match.tolist(),[True,False,True,True])
        self.assertEqual(z.isolated.tolist(),[True,True,False,False])
        r.beams=1
        self.assertFalse(score(b[b.beam==0],r).isolated.any())

    def test_repeats(self):
        a=pd.DataFrame(dict(hz=[20.,28.,25.,29.,20.],scan=[3,7,6,1,3],
                            day=1,snr=11.,other_hz=50.))
        a['rest_hz']=a.hz
        for width,expected in [(0,1),(4,3),(7,3),(8,3),(9,4)]:
            self.assertEqual(peak_span(a.hz.to_numpy(),a.scan.to_numpy(),width),expected)
            self.assertEqual(max([1]+[p['nscan'] for p in pairs(a,width)]),expected)
        self.assertEqual(peak_span(np.array([]),np.array([])),0)

    def test_sky(self):
        self.assertAlmostEqual(distance(359.,0.,1.,0.),2.)
        self.assertAlmostEqual(distance(0.,89.,180.,89.),2.)


class Published(unittest.TestCase):
    def test_comet(self):
        c=table('counts')
        self.assertEqual((len(c),c.raw.sum(),c.target.sum()),(38,6866899,193710))
        a=c[(c.beams>1)&c.session.str.startswith('2025-11')]
        self.assertEqual((a.motion.sum(),a.both.sum()),(114,1))
        reps=table('repeat')
        self.assertFalse((reps.day==20251219).any())
        d=table('time_shifts')
        self.assertEqual(d.loc[d.offset_min==0,'scans_8Hz'].item(),3)
        shifted=d[abs(d.offset_min)>=60]
        self.assertEqual((len(shifted),(shifted.scans_8Hz>=3).sum()),(1322,593))
        sky=table('pointing')
        dec=sky[sky.month=='2025_12']
        self.assertEqual(len(dec),7)
        self.assertTrue((dec.nearest_label_deg>10).all())
        self.assertTrue((dec.closest_utc.str.startswith('2025-12-10')).all())
        self.assertLess(dec.direct_arcsec.max(),3.)
        checks=table('injections').set_index('scenario')
        self.assertEqual(checks.loc['moving','three_scans'],2000)
        self.assertEqual(checks.loc[['shared','reversed'],'passed'].sum(),0)

    def test_nov5(self):
        d=table('nov5_followup')
        a=d[d.scan==1]
        b=d[d.scan==2]
        self.assertEqual((len(a),len(b)),(64,64))
        self.assertEqual((abs(a.offset_hz)<4.8).sum(),1)
        self.assertLess(abs(a.offset_hz).max(),47.)
        self.assertGreater(abs(b.offset_hz).min(),4760.)

    def test_stars(self):
        h=table('planet_hosts')
        self.assertEqual((h.hip.nunique(),len(h),h.mjd.count()),(87,1257,1249))
        self.assertEqual(h.motion.sum(),31)
        self.assertEqual(h[h.both].group.tolist(),[1368])
        self.assertAlmostEqual(h[h.both].mhz.item(),1495.983314)
        tests=table('host_controls').set_index('test')
        self.assertEqual(tests.loc['isolated_events','as_high'],5723)
        t=table('off_source')
        x=t[t.panel.isin([2,4])]
        self.assertEqual((len(x),x.group.nunique()),(10,5))
        self.assertTrue((x.track>x.control_max).all())


if __name__=='__main__':unittest.main()
