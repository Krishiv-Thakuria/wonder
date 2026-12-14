"""Audit the only reverse search solution with another night inside 1 arcsec."""
import argparse,time
import pandas as pd,numpy as np
from sky import AS,norm,vec,elements,dtype
from survey_api import ROOT
from survey_back import survey_type
from survey_conflicts import stationary
from season_identify import lookup,hits
from survey_validate import exposures,assess
from refit import makefit
from verify_visits import residual

key='far-827704'
dest=ROOT/'reverse3'


def data(frozen):
    if frozen:
        d=pd.read_csv('measurements/reverse162.csv')
        a=np.zeros(len(d),dtype=dtype)
        for col in a.dtype.names:
            a[col]=d[col].fillna(' ').to_numpy() if col in ('name','code','band') else d[col]
        return a,float(d.epoch.iloc[0]),d.iloc[0][['x','y','z','vx','vy','vz']].values.astype(float)
    s=np.load(dest/(key+'.npz'))
    m=np.memmap(dest/'obs.bin',dtype=survey_type,mode='r')
    y=m[m['name']==b'100112_14409']
    assert len(y)==1
    a=np.r_[s['train'],s['additional'],y.astype(dtype)]
    d=pd.DataFrame(a)
    for c in ('name','code','band'):d[c]=d[c].str.decode('ascii').str.strip()
    d['epoch']=float(s['epoch'])
    for j,c in enumerate(['x','y','z','vx','vy','vz']):d[c]=s['state'][j]
    d.to_csv(dest/'case.csv',index=False)
    return a,float(s['epoch']),s['state']


def orbit(a,t,s):
    g=makefit(a[:-1],t,s)
    print('before adding last position',residual(g,a[-1:]))
    f=makefit(a,t,s)
    print('joint',f.rms,elements(f.state),flush=True)
    for name in np.unique(a['name']):
        omit=a['name']==name
        h=makefit(a[~omit],t,f.state)
        print(name,'miss',residual(h,a[omit]),'distance',elements(h.state)['r'],flush=True)
    return f


def test(a):
    cache=ROOT/'skybot'
    cache.mkdir(exist_ok=True,parents=True)
    d=pd.DataFrame(a[-2:])
    d['id']=d.name.str.decode('ascii').str.strip()
    d['V']=d.mag
    for r in d.itertuples():
        try:
            lookup(r,cache)
            print('identification',r.id,hits(d,cache),flush=True)
        except Exception as e:print('unavailable',type(e).__name__,flush=True)
        time.sleep(15)
    for j in [0,2,4]:
        v=a[j:j+2]
        try:
            print('static',v['name'][0],stationary(str(v['line'][0]),v['ra'].mean(),v['dec'].mean()),flush=True)
        except Exception as e:print('unavailable',type(e).__name__,flush=True)


def images(a,f):
    e=exposures()
    e['mid']=e.mjd+e.exptime/172800
    # Ensure the image search uses neither 2017 position in its scoring.
    e=e[np.min(abs(e.mid.to_numpy()[:,None]-a['mjd']),axis=1)>2.]
    e=e[(e.ra.between(5,17))&(e.dec.between(-5,4))].copy()
    p,c,_=f.predict(e.mid.to_numpy(),'W84')
    e['ra0'],e['dec0']=p.T
    e['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    e['off']=AS*norm(vec(*p.T)-vec(e.ra,e.dec))/3600
    e['expected']=np.median(a['mag'])-e['filter'].map({'g':-.43,'r':.30,'i':.54,'z':.68,'VR':.10})
    e['margin']=e.depth95-e.expected
    e=e[(e.off<.85)&(e.margin>.6)&(e.sigma<.7)].copy()
    e['key']=key
    e['rank']=e.margin-2*e.sigma-e.off
    e=e.sort_values('rank',ascending=False)
    print(len(e),'visits',flush=True)
    e=e.loc[~e.mid.astype(int).duplicated()].head(3)
    e.to_csv(dest/'case-images.csv',index=False)
    start=time.time()
    for r in e.itertuples():
        if time.time()-start>245:break
        print('trying',r.expnum,r.expected,r.sigma,flush=True)
        try:print(assess(r),flush=True)
        except Exception as exc:print('unavailable',type(exc).__name__,flush=True)
        time.sleep(12)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    p.add_argument('--identify',action='store_true')
    p.add_argument('--stack',action='store_true')
    p.add_argument('--images',action='store_true')
    args=p.parse_args()
    dest.mkdir(exist_ok=True,parents=True)
    a,t,s=data(args.frozen)
    f=orbit(a,t,s)
    if args.frozen:
        ref=pd.read_csv('measurements/reverse-static.csv')
        v=vec(a['ra'][:2].mean(),a['dec'][:2].mean())
        ref['offset']=norm(vec(ref.ra,ref.dec)-v)*AS
        print('persistent counterpart',ref.nsmallest(1,'offset').to_string(index=False))
    if args.stack:
        from survivor_refs import score
        center=[a['ra'][:2].mean(),a['dec'][:2].mean()]
        print('fixed stack',score('reverse-8281807',center))
    if args.identify:test(a)
    if args.images:images(a,f)
