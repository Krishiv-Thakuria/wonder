"""Reconstruct two competing 2019 DECam links and identify a different 2014 track."""
from decam_branch import *
from decam_angularmodels import proximity
from south_twofit import Gravity,solve
from orbit import Fit
from sky import elements
from pathlib import Path
import sys,shutil
archive=Path('measurements/branch-2019')

def freeze():
    archive.mkdir(exist_ok=True)
    m=field/'joint1'
    for name in ['new-close.csv','same-close.csv','background.csv']:
        shutil.copyfile(m/name,archive/name)
    g=pd.read_csv(ROOT/'dad'/'reported.csv')
    g[g.name=='GCT0309'].to_csv(archive/'GCT0309.csv',index=False)
    a=points(field,all_visits())
    used=set()
    for label,source in [('all',m/'full'/'screen.csv'),('alternate',field/'joint3'/'motion.csv'),
              ('walk',field/'path1'/'motion.csv'),('follow',field/'path1'/'GCT0309'/'matched.csv'),
              ('distant',work/'1506'/'limit'/'motion.csv')]:
        x=pd.read_csv(source)
        raw=x.iloc[:,:13].copy()
        assert raw.columns[-1]=='filter'
        raw['mjd']=x.mjd-x.exptime/172800.
        if label in ['walk','alternate']:assert set(raw.measid)<=set(a.measid)
        used.update(raw.exposure)
        raw.to_csv(archive/(label+'.csv'),index=False)
    ex=all_visits()
    ex[ex.exposure.isin(used)].to_csv(archive/'visits.csv',index=False)
    shutil.copyfile(work/'1506'/'limit'/'tractor.csv',archive/'static.csv')

def positions(name,ex):
    z=timed(pd.read_csv(archive/(name+'.csv')),ex)
    assert z.expnum.is_unique
    return z.assign(code='W84',sigma=z.sig,ratio=z.fwhm/ex.set_index('expnum').fwhm.loc[z.expnum].to_numpy())
def nearest(x,y):
    t=y.mjd.to_numpy()
    u=predict(x[statecols].to_numpy(),tdb(t)-x.epoch.iat[0],observer(t,'W84'))[0]
    return AS*norm(u-vec(y.ra,y.dec))

def backgrounds(x,table):
    d=x.groupby('objectid')[['ra','dec']].mean().rename_axis('id').reset_index()
    b=proximity(d,pd.read_csv(archive/table))
    print(b[['id','sep','type','bands5']].round(4).to_string(index=False))
    return b
def split(ex):
    x=positions('all',ex)
    y=positions('alternate',ex)
    base=x[x.objectid.isin(groups[1].split())]
    assert len(set(x.measid)&set(y.measid))==5
    a=pd.read_csv(archive/'new-close.csv')
    b=pd.read_csv(archive/'same-close.csv')
    ids=set(a[a.miss<1].id)|set(b[b.miss<1.25].id)|set(base.objectid)
    assert ids==set(x.objectid)
    for z in [base,y]:
        q=profile(z,nr=1120,nv=29)
        t=q[q.delta<9.]
        print('two nights',len(z),q.iloc[0][['chi','r','H']].round(4).to_dict())
        other=x[~(x.mjd-.6).astype(int).isin((z.mjd-.6).astype(int))]
        v=nearest(t,other).min(axis=0)
        print('five other observations, minimum offsets',v.round(3))
        if len(z)==35:assert v.max()<.6
        else:assert v.min()>10.
    print('other group relative width',y[y.objectid=='119857_12703'].ratio.median())
    backgrounds(y[y.objectid=='119857_12703'],'background.csv')
    a=profile(x,nr=1150,nv=31)
    t=a[a.delta<9]
    print('profile range',np.round([t.r.min(),t.r.max(),t.H.min(),t.H.max()],4))
    g=Gravity(55000.,62000.)
    f,res=solve(x,a.iloc[0],g)
    print('all',len(x),{k:round(float(res[k]),5) for k in ['r','H','q','chi','rms','maxerr']})
    assert len(x)==63 and 45.<res['r']<46. and res['rms']<.16
    n=(x.mjd-.6).astype(int)
    assert n.nunique()==5
    for k in sorted(set(n)):
        y=x[n==k]
        h,r=solve(x[n!=k],a.iloc[0],g)
        u,c,_=h.predict(y.mjd,y.code.to_numpy())
        err=AS*norm(vec(*u.T)-vec(y.ra,y.dec))
        print('omit',k,len(y),'median/worst',np.round([np.median(err),err.max()],4),
              'major median',round(np.median(np.sqrt(np.linalg.eigvalsh(c)[:,1])),4))
def known(ex):
    z=positions('walk',ex)
    v=positions('follow',ex)
    m=pd.read_csv(archive/'GCT0309.csv')
    s=profile(z,nr=1210,nv=31)
    s=s[s.delta<9]
    i=np.argmin(norm(nearest(s,m)))
    f=Fit(m.mjd,'W84',m.ra,m.dec,.135,epoch=s.epoch.iat[0],limits=(55000.,62000.)).solve(s.iloc[i][statecols].to_numpy(float))
    d=pd.concat([z,v],ignore_index=True).sort_values('mjd')
    u=f.predict(d.mjd.to_numpy(),'W84')[0]
    err=AS*norm(vec(*u.T)-vec(d.ra,d.dec))
    delta=np.min(abs(d.mjd.to_numpy()[:,None]-m.mjd.to_numpy()),axis=1)*86400.
    print('GCT0309',len(m),'published',len(d),'NSC',sum(delta<3.),'overlapping within three seconds')
    print('nominal offsets',err.round(4))
    assert len(d)==16 and d.expnum.is_unique and err.max()<.23
    print('additional exposures',d.expnum.to_numpy()[delta>3.])
def edge(ex):
    x=positions('distant',ex)
    s=profile(x,nr=2470,nv=41)
    print('two dates in 2015',s.iloc[0][['r','H','chi']].round(4).to_dict())
    t=backgrounds(x,'static.csv')
    assert len(t)==2 and t.extended.all() and t.sep.max()<.22
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    ex=pd.read_csv(archive/'visits.csv')
    split(ex)
    known(ex)
    edge(ex)
