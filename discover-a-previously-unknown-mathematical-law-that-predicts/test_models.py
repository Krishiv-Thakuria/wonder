import itertools
import unittest
import numpy as np
import pandas as pd
from numpy.testing import assert_allclose

from design import features,weights
from tracks import Track, HOUR, RADIUS, displacement, dot, unit, windows
from states import infer,kappa
from scipy.special import i1e,i0e
from fetch import studies,SPLITS

def example(n=601,straight=False):
    rng=np.random.default_rng(4021)
    steps=np.full(n,100+0j) if straight else rng.normal(size=n)*100+1j*rng.normal(size=n)*100
    a=steps.cumsum()
    return Track(dict(id='fake',cluster='fake',species='synthetic',group='test'),
                 0,np.arange(n)*HOUR,np.column_stack([a.real,a.imag])/RADIUS)

class Tests(unittest.TestCase):
    def test_split(self):
        self.assertEqual([len(studies(k)) for k in SPLITS],[49]*3)
        seen={}
        for k in SPLITS:
            for s in studies(k):
                for name in [s['cluster'],s['id'].split('_')[0],s['doi'],' '.join(s['species'].split()[:2]).lower()]:
                    if name:
                        self.assertEqual(seen.setdefault(name,k),k)
    def test_heading(self):
        d=displacement(np.deg2rad(np.array([[179.,0.],[0.,0.]])),np.deg2rad(np.array([[-179.,0.],[0.,2.]])))
        assert_allclose(d,np.deg2rad(2)*RADIUS*np.array([1,1j]))
        self.assertEqual(unit(0j),0j)
        self.assertAlmostEqual(dot(1j,-1j),-1)
    def test_regular(self):
        tr=example(straight=True)
        for stride in (1,2):
            for gap in (0,1):
                h,f,i,dt=windows(tr,gap=gap,stride=stride)
                assert_allclose(h,i[:,None]+stride*np.arange(-3,1))
                assert_allclose(f,i[:,None]+stride*np.arange(gap,gap+2))
                self.assertEqual(dt,HOUR*stride)
        d=features(tr,extra=True,hmm=True)
        assert_allclose(d.u,1)
        assert_allclose(d.y,1)
        assert_allclose(d.crw,1)
        assert_allclose(d.r3,-800)
        assert_allclose(d.d1_1,-2300)
        self.assertTrue((d.hmm.values.real>.9).all())
    def test_future_blind(self):
        tr=example()
        d=features(tr,extra=True,hmm=True)
        cutoff=401
        # Replace every location after the selected origin, keeping time fixed.
        tr.xy[cutoff+1:]=tr.xy[cutoff+1:][::-1]
        e=features(tr,extra=True,hmm=True)
        predictors=d.select_dtypes(include=[np.number]).columns.drop(['y','nextstep'])
        assert_allclose(d.loc[d.i<=cutoff,predictors],e.loc[e.i<=cutoff,predictors])
        self.assertTrue((d.y[d.i==cutoff]!=e.y[e.i==cutoff]).all())
    def test_break(self):
        tr=example()
        tr.time[292:]+=24*HOUR
        h,f,i,dt=windows(tr)
        self.assertFalse(((h[:,0]<292)&(f[:,-1]>=292)).any())
    def test_weights(self):
        df=pd.DataFrame(dict(study=['a','b','a','c','c','c'],animal=[0,1,0,0,1,0],cluster=[0,0,0,1,1,1]))
        assert_allclose(weights(df),[.125,.25,.125,.125,.25,.125])
    def test_concentration(self):
        r=np.array([-.81,.52])
        k=kappa(r)
        assert_allclose(i1e(k)/i0e(k),r,atol=1e-5)
    def test_forward_backward(self):
        P=np.array([[.75,.25],[.4,.6]])
        E=np.array([[.2,.75],[.6,.33],[.1,.5],[.8,.1]])
        for starts in ([True,False,False,False],[True,False,True,False]):
            obs,trans,ll=infer(E,starts,P)
            weights0=np.zeros_like(E)
            transitions=np.zeros_like(P)
            mass=0.
            for path in itertools.product(range(2),repeat=4):
                p=1.
                for i,j in enumerate(path):
                    p*=E[i,j]*(.5 if starts[i] else P[path[i-1],j])
                for i,j in enumerate(path):
                    weights0[i,j]+=p
                    if not starts[i]:
                        transitions[path[i-1],j]+=p
                mass+=p
            assert_allclose(obs,weights0/mass)
            assert_allclose(trans,transitions/mass)
            self.assertAlmostEqual(ll,np.log(mass))

if __name__=='__main__':
    unittest.main()
