"""Reproduce the July orbit and test how dropping the first exposure changes it."""
from rubin_intact import *
from rubin_prior import sources
from rubin_within_prior import fit
from sky import unit
import argparse
dest=Path('measurements')
label='069-0-1'
target=['05508M','0550DO','0550DQ','06T009']
def freeze():
    d,r=initial(label)
    v=pd.read_csv(area/f'{label}-complete.csv',dtype={'code':str,'name':str})
    v.to_csv(dest/'july-groups.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    pd.DataFrame([r]).to_csv(dest/'july-orbit.csv',index=False)
    pd.read_csv(area/f'{label}-more.csv').to_csv(dest/'july-full.csv',index=False)
    for name in ['initial','old']:
        pd.read_csv(area/f'prior/{label}-{name}.csv').to_csv(dest/f'july-PN5-{name}.csv',index=False)
def report(full=False):
    v=pd.read_csv(dest/'july-groups.csv.gz',dtype={'code':str,'name':str})
    r=pd.read_csv(dest/'july-orbit.csv').iloc[0]
    a=pd.read_csv(dest/'july-full.csv')
    d=a[a.seed].copy()
    g=force(d,r)
    assert len(d)==4 and len(a)==5
    co,_,_=g.predict(a.utc.values,'X05')
    err=AS*norm(vec(*co.T)-vec(a.ra,a.dec))
    np.testing.assert_allclose(err,a.miss,atol=.001)
    print('alerts',len(a),'nights',a.utc.astype(int).nunique(),'days',np.ptp(a.utc),'median V',a.V.median(),
          'recovered extra',err[~a.seed])
    _,b=sources()
    flags=a.measurement_id.isin(b.diaSourceId)
    print('published alert IDs',sum(flags))
    p=pd.read_csv(dest/'july-PN5-old.csv',dtype={'code':str})
    z=pd.read_csv(dest/'july-PN5-initial.csv').iloc[0]
    fit(p,d.assign(prior=False,key=label),z)
    print('seed RMS',g.rms)
    for w in (None,.0022,.0011,.0004):
        f=force(a,r,w)
        _,_,dist=f.predict(a.utc.values,'X05')
        e=elements(f.state)
        u=unit(f.state[:3])
        H=np.median(a.V-5.*np.log10(e['r']*dist))
        print('prior',w,'rms',f.rms,'r',e['r'],'linear sigma',np.sqrt(u@f.cov[:3,:3]@u),'H',H,
              'D_04',1329/.2*10**(-.2*H),'p400',(1329./400*10**(-.2*H))**2)
    for n,b in v[v.name.isin(target)].groupby('name'):
        assert len(b)==3 and b.mag.iloc[0]<19 and b.mag.isna().sum()==2
        for use in [b.iloc[1:],b]:
            z=arc(d,g,use)
            print(n,len(use),b.mag.iloc[0],{k:round(float(y),4) for k,y in z.items()})
    if full:screen(v,d,g)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--full',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    report(a.full)
