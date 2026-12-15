"""Replay PS1 warp tests from compressed pixel scores, with optional image retrieval."""
from vst_stack import *
from pathlib import Path
import shutil

def where(key):
    return Path('measurements')/f'vst-ps1-{key}'

def freeze(key,limit):
    path,g=orbit(key)
    d,z,c,pick=experiment(key,limit)
    plan=pd.read_csv(path/'ordered.csv').head(limit)
    plan=plan[plan.order==0].copy()
    assert all((path/r.shortname).is_file() for r in plan.itertuples())
    plan['sha256']=[hashlib.sha256((path/n).read_bytes()).hexdigest() for n in plan.shortname]
    plan['valid']=plan.shortname.isin(d.shortname)
    plan.to_csv(str(where(key))+'-plan.csv',index=False)
    shutil.copyfile(path/'scores.npz',where(key).with_suffix('.npz'))
    shutil.copyfile(path/'measured.csv',where(key).with_suffix('.csv'))

def replay(key,images=False):
    path,g=orbit(key)
    p=pd.read_csv(str(where(key))+'-plan.csv')
    d=pd.read_csv(where(key).with_suffix('.csv'))
    assert np.all(p[p.valid].shortname.values==d.shortname.values)
    assert p.mjd.astype(int).is_unique and p.shortname.is_unique
    co,cov,dist=g.predict(p.mjd.values,'F51')
    assert np.max(AS*norm(vec(*co.T)-vec(p.pred_ra,p.pred_dec)))<.003
    assert np.max(abs(p.sigmax-np.sqrt(np.linalg.eigvalsh(cov)[:,1])))<.002
    print('key',key,'fit',round(g.rms,4),'plan',len(p),'V for injections',vref[key],flush=True)
    with np.load(where(key).with_suffix('.npz'),allow_pickle=False) as f:
        z,c,pick=f['z'],f['planted'],f['pick']
    assert z.shape==(len(d),len(shifts),65) and c.shape==(len(d),len(pick),65)
    np.testing.assert_allclose(d.nominal,z[:,0,0],atol=2.e-5)
    a,q=report(key,d,z,c,pick)
    if images:
        for r in p.itertuples():
            fn=retrieve(r,size=196,folder=path)
            if hashlib.sha256(fn.read_bytes()).hexdigest()!=r.sha256:
                print('byte difference, checking pixel scores',r.shortname,flush=True)
            time.sleep(8)
        out,new,sim,test=experiment(key,len(p),plan=p)
        assert list(out.shortname)==list(d.shortname)
        np.testing.assert_array_equal(test,pick)
        np.testing.assert_allclose(new,z,atol=.002,rtol=.0001,equal_nan=True)
        np.testing.assert_allclose(sim,c,atol=.002,rtol=.0001,equal_nan=True)
    return len(p),len(d),sum(q[:,0]>5),sum(np.isfinite(q[:,0])),sum(a[pick,0]>5),sum(np.isfinite(a[pick,0]))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',type=int)
    p.add_argument('--images',action='store_true')
    p.add_argument('keys',nargs='*',type=int)
    a=p.parse_args()
    totals=np.zeros(6,dtype=int)
    for key in a.keys or [0,666,613,619,635]:
        if a.freeze:freeze(key,a.freeze)
        r=replay(key,a.images)
        if key:totals+=r
    print('excluding control: planned, valid, planted, eligible, blank peaks, eligible',totals)
