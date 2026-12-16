"""Offline tests of an apparent seven-position, two-apparition object."""
import gzip,hashlib
from sky_jointpixels import *
from ztf_frames import cut

def export():
    f,d=measurements(packet)
    a=meta(188.65,-3.20,60060,60115,1.4)
    q=plan(f,a).head(8).copy()
    t=pd.read_csv(p/'results.csv').set_index('pid')
    assert len(t)==len(q)==8
    for r in q.itertuples():
        raw=cut(r,r.lon,r.lat)
        assert hashlib.sha256(raw).hexdigest()==t.loc[r.pid,'sha']
        (packet/f'{r.pid}.fits.gz').write_bytes(gzip.compress(raw,mtime=0))
    q[['mjd','pid','lon','lat','sigma','filtercode','obsjd','field','filefracday','ccdid','imgtypecode','qid']].join(t[['sha']],on='pid').to_csv(packet/'images.csv',index=False)
    z=pd.concat([pd.read_csv(p/name)[['mjd','label','jplra','jpldec']] for name in
                 ['jpl2173391856.csv','jpl106775819.csv','ztfjpl.csv']]).sort_values('mjd')
    z.to_csv(packet/'numbered.csv',index=False)

def replay():
    f,d=measurements(packet)
    z=pd.read_csv(packet/'numbered.csv')
    y=d.sort_values('mjd').reset_index(drop=True)
    assert max(abs(y.mjd-z.mjd))<1.e-7
    z['sep']=norm(vec(y.ra,y.dec)-vec(z.jplra,z.jpldec))*AS
    print(z.groupby('label').sep.agg(['size','median','max']).round(4).to_string())
    q=pd.read_csv(packet/'images.csv')
    rd,c,_=f.predict(q.mjd.to_numpy(),'I41')
    assert max(AS*norm(vec(*rd.T)-vec(q.lon,q.lat)))<.01
    assert np.min(abs(q.mjd.to_numpy()[:,None]-d.mjd.to_numpy()))>1.
    scores=[]
    for r in q.itertuples():
        raw=gzip.decompress((packet/f'{r.pid}.fits.gz').read_bytes())
        assert hashlib.sha256(raw).hexdigest()==r.sha
        fun,info=profile(r,raw)
        expected=info['expected']*10**(.4*(20.5-19.35))
        offsets=np.mgrid[-20:21:2.,-20:21:2.].reshape(2,-1).T
        offsets=offsets[(norm(offsets)>6)&(norm(offsets)<21)]
        samples=fun(offsets)
        print(r.pid,round(r.mjd,5),'sigma',round(r.sigma,3),'response',round(info['score'],2),
              'model',round(expected,2),'exceed',sum(samples>=info['score']),'of',len(samples))
        scores.append(info['score'])
    print('largest response',max(scores))

if __name__=='__main__':replay()
