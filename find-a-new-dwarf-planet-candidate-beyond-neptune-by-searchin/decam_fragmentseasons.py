"""Use the 2015 ITF triplets and 2017 DECam runs to predict 2016 measurements."""
from decam_fragmentprior import *
from canfind_chain import residual
from rubin_within_prior import original
from known import Catalog
from proximity import state
cases=[(0,'S040973'),(2,'S041015')]
def series(p,label):
    x=pd.read_csv(p/'motion.csv').assign(code='W84')
    y=pd.read_csv(p/'itf.csv',dtype={'code':str})
    y=y[y.name.str.strip()==label].assign(sig=.27)
    assert x.measid.is_unique and x.expnum.is_unique and len(y)==3 and y.mjd.is_unique
    return x,y
def fit(x,y):
    # Initialize a new search from just the 2017 arc.
    candidates=profile(x,nr=770,nv=31)
    s=candidates[candidates.delta<9]
    t=y.mjd.to_numpy()
    gap=AS*norm(predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0]-vec(y.ra,y.dec))
    h=s.iloc[np.argmin(gap.mean(axis=1))]
    z=pd.concat([x,y],ignore_index=True)
    f=Fit(z.mjd,z.code.to_numpy(),z.ra,z.dec,z.sig,epoch=h.epoch,limits=(55000.,62000.)).solve(h[statecols].to_numpy(float))
    print('joint',len(z),f.rms,norm(f.res).max(),'orbit',np.round([elements(f.state)[k] for k in ('a','q','inc','e','r')],5),flush=True)
    return f,z
def compare(f,z,a):
    pub=a.assign(sig=.25)
    err,unc=residual(f,pub)
    print('2016',len(pub),'code',pub.code.unique(),'maximum',max(err),'median',np.median(err),'sigma',max(unc),flush=True)
    if np.median(err)>5.*max(unc)+1.:return
    d=pd.concat([z,pub],ignore_index=True)
    g=Fit(d.mjd,d.code.to_numpy(),d.ra,d.dec,d.sig,epoch=f.epoch,limits=(55000.,62000.)).solve(f.state)
    print('all',len(d),'joint',g.rms,'max',max(norm(g.res)),'e',elements(g.state)['e'])
    for name in (2015,2016,2017):
        keep=pd.to_datetime(d.mjd,unit='D',origin='1858-11-17').dt.year!=name
        train=d[keep];test=d[~keep]
        h=Fit(train.mjd,train.code.to_numpy(),train.ra,train.dec,train.sig,epoch=g.epoch,limits=(55000.,62000.)).solve(g.state)
        err,sig=residual(h,test)
        print('omit',name,len(test),'max',max(err),'median',np.median(err),'major',max(sig))
    return g

def known(f,c):
    for t in [57475.,57126.,57833.,61120.]:
        ra,dec=f.predict(np.array([t]),'W84')[0][0]
        near=c.near(t,'W84',ra,dec,6)
        print(t,ra,dec,near[:4],flush=True)

if __name__=='__main__':
    c=Catalog()
    for k,name in cases:
        p=store/'13'/f'track-{k}'/'long'
        print(name,flush=True)
        f,z=fit(*series(p,name))
        known(f,c)
        if k==0:
            a=p/'arc.csv'
            if not a.exists() and not (ROOT/'halt').exists():original('2016 FB59').to_csv(a,index=False)
            if a.exists():compare(f,z,pd.read_csv(a,dtype={'code':str}))
