"""Independent search for the earlier arc of 2015 KO162 in the June exposures."""
from decam_g5six import *
from canfind_profile import profile,predict,statecols
from sky import observer,tdb,lonlat
from contextlib import contextmanager
from types import SimpleNamespace
from urllib3.exceptions import HTTPError
storage=ROOT/'ko15'
def constraints():
    x=pd.read_csv(root/'published.csv')
    x=x[x.site=='W84'].copy()
    x['sig']=.37
    x['V']=x.mag+.3
    q=profile(x,nr=3001,nv=101,bounds=(27.,84.))
    return x,q[q.delta<12.]
def point(s):
    x=pd.read_csv(dest/'mosaic.csv')
    x=x[x.expnum.isin([453597,453606,453615,452575,452584,452593])].copy()
    t=x.mid.to_numpy()
    sky=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iat[0],observer(t,'W84'))[0]
    ra,dec=lonlat(sky)
    x['pra']=.5*(ra.max(axis=0)+ra.min(axis=0))
    x['pdec']=.5*(dec.max(axis=0)+dec.min(axis=0))
    return x.set_index('expnum',drop=False),sky
@contextmanager
def saved(url,**kw):
    src=storage/'453606.part'
    with src.open('rb') as f:
        yield SimpleNamespace(raw=f,headers={'Content-Length':str(src.stat().st_size)},raise_for_status=lambda:None)
def extract(order):
    x,s=constraints()
    d,sky=point(s)
    print('states',len(s),s.r.min(),s.r.max(),flush=True)
    for i,n in enumerate(order):
        if stop() or (storage/'stop').exists():return
        r=d.loc[n]
        print('target',n,r.pra,r.pdec,flush=True)
        path=home/f'ko-{n}.fits'
        if path.exists():continue
        local=n==453606 and (storage/'453606.part').exists()
        try:
            f=crop(r,limit=28,prefix='ko',get=saved if local else requests.get)
            if f is None:print('outside',n,flush=True)
            else:print('saved',n,f.stat().st_size,time.ctime(),flush=True)
        except (requests.RequestException,ValueError,AssertionError,HTTPError) as e:
            print('interrupted',type(e).__name__,str(e)[:119],flush=True)
            return
        if not local:time.sleep(96)
if __name__=='__main__':extract(list(map(int,sys.argv[1:])))
