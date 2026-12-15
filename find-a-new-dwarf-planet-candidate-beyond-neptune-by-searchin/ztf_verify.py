"""Verify the fixed and selected ZTF stacks from individual nightly measurements."""
from ztf_pixels import *


def check(k):
    p,a,r,z=[pd.read_csv(saved/f'irsa-{k}-{key}.csv') for key in ['plan','measured','offsets','added']]
    assert len(a)==len(p)==p.pid.nunique()==p.date.nunique()
    assert (p.pid==a.pid).all() and np.allclose(p.mjd,a.mjd,rtol=0.,atol=1.e-7)
    assert np.allclose(p.lon,a.lon) and np.allclose(p.lat,a.lat)
    assert a.sha.str.fullmatch('[0-9a-f]{64}').all()
    assert r.east.iloc[0]==r.north.iloc[0]==0 and len(r)==373
    w=a.expected.to_numpy().clip(1,12)
    for col,ref in [('score','fixed'),('selected','best')]:
        value=np.dot(a[col].values.clip(-4.5,4.5),w)/np.linalg.norm(w)
        assert abs(r[ref].iloc[0]-value)<1e-6
    assert np.allclose(r.alternate,(r.half0+r.half1)/2)
    report(k,a,r)
    z['pass5']=z.score>5.
    print('pixel tests',z.groupby('mag').pass5.sum().to_dict())
    print('bands',a.band.value_counts().to_dict(),'range',a.mjd.min(),a.mjd.max())


if __name__=='__main__':
    for k in [5,6,0]:check(k)
