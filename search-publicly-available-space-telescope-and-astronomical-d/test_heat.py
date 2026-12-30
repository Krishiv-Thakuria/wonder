"""Offline checks for the infrared search, archive accounting and event depths."""
from pathlib import Path
import unittest
import numpy as np
import pandas as pd
from astropy.wcs import WCS
from types import SimpleNamespace
from heat_position import fit
from heat_data import FIG
from heat_control import STAR


def get(name):
    return pd.read_csv(FIG/(name+'.csv'),dtype={'GaiaEDR3':str,'source_id':str})


class TestHeat(unittest.TestCase):
    def test_sample(self):
        d=get('ranking')
        self.assertEqual([len(d),d.clean.sum(),d.quiet.sum(),d.single.sum(),d.field.sum()],[412,142,65,38,31])
        self.assertTrue((d.score>=3).all())
        self.assertEqual(d.loc[d.xrow==3778,'GaiaEDR3'].item(),STAR)
        q=get('positions')
        self.assertEqual((len(q),q.xrow.nunique()),(62,62))
        self.assertEqual(set(q.loc[q.candidate,'xrow']),set(q.loc[~q.candidate,'matched_to']))
        for b in ['span_w1','span_w2']:
            self.assertEqual(q.loc[q[b].idxmax(),'GaiaEDR3'],STAR)

    def test_synthetic_position(self):
        r=SimpleNamespace(xra=187.,xdec=-12.)
        w=WCS(naxis=2)
        w.wcs.crpix=[31,31]
        w.wcs.crval=[r.xra,r.xdec]
        w.wcs.cdelt=[-2.75/3600,2.75/3600]
        w.wcs.ctype=['RA---TAN','DEC--TAN']
        y,x=np.indices((61,61))
        rng=np.random.default_rng(832)
        for cx,cy in [(30.,30.),(31.15,29.24),(28.55,31.51)]:
            im=300*np.exp(-((x-cx)**2+(y-cy)**2)/(2*(6.5/2.35482/2.75)**2))+rng.normal(34,1,x.shape)
            e,n,h=fit((im,w,(30.,30.),0),r,3)
            np.testing.assert_allclose([e,n],[-2.75*(cx-30),2.75*(cy-30)],atol=.04)
            self.assertGreater(h,200)

    def test_ground(self):
        q=get('optical')
        self.assertTrue(q.expid.is_unique)
        a=q[(q.filtercode=='zi')&(q.loss>.70)]
        self.assertEqual((len(a),a.field.nunique()),(4,2))
        np.testing.assert_allclose(1-10**(-.4*(a.mag-a.sky_offset-a.baseline)),a.loss,atol=1e-6)
        self.assertTrue((a.nref>=7).all())
        self.assertTrue((a.ref_dimmest<.06).all())
        self.assertTrue((a.delta>1.3).all())
        self.assertEqual(sorted(a.date.str[:10].unique()),['2022-09-24','2023-11-09'])

    def test_tess(self):
        t=get('half_hours')
        a=get('sectors')
        self.assertEqual((a.n.sum(),a.bins.sum(),len(t)),(29691,6760,6760))
        self.assertEqual(set(t.sector),{4,31,42,43,44,70,71})
        u=t[t.sector==71]
        self.assertLess(abs(u.loc[u.flux.idxmin(),'utc']-60257.331)*24,1.)
        q=get('localization')
        self.assertLess(q.offset_pix.max(),.26)
        self.assertLess(q.loc[q.selection=='ztf','offset_pix'].item(),.20)
        for k in ['core','flux','wide']:
            on=u[abs(u.utc-60257.331)*24<.8][k]
            off=u[(abs(u.utc-60257.331)*24).between(10,20)][k]
            self.assertLess(on.median()/off.median(),.45)

    def test_gaia(self):
        d=get('gaia_epochs')
        a=d[d.accepted]
        test=a[abs(a.relative_ratio-1)<.05]
        self.assertEqual([len(d),len(a),len(test)],[70,44,42])
        self.assertLess(abs(test.g_mag.corr(test.color,'spearman')),.10)
        pair=test[test.g_mag.between(17.09,17.10)]
        self.assertEqual(len(pair),2)
        self.assertLess(np.ptp(pair.g_mag),.005)
        ratio=pair.bp_flux/pair.rp_flux
        self.assertAlmostEqual(ratio.max()/ratio.min(),2.056,places=3)
        self.assertTrue((get('gaia_source').source_id==STAR).all())
        self.assertEqual(get('gaia_source').phot_variable_best_class.item(),'YSO')

    def test_local_ensemble(self):
        t=get('local_infrared')
        self.assertGreater(t.w1.corr(t.w2),.9)
        for band,w in get('comparison').groupby('band'):
            self.assertEqual(w.source.nunique(),25)
            self.assertTrue(w.loc[w.span.idxmax(),'source'].startswith('J025259.75'))
            self.assertAlmostEqual(w.span.max(),t[band].quantile(.9)-t[band].quantile(.1),places=6)


if __name__=='__main__':unittest.main()
