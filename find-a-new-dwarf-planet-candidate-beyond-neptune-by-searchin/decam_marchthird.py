"""Check the combined identification on DECam images from the other calendar years."""
from decam_marchid import *
from decam_colorextra import query
from sky import observer,tdb,lonlat
from survey_api import nsc,write,ROOT
def plan(p):
    a=pd.read_csv(p/'solutions.csv').iloc[1]
    x=pd.read_csv(p/'updated.csv')
    f=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=a.epoch,limits=(55000.,62000.))
    d=pd.read_csv(p/'other-possible.csv')
    d=d[(d.mjd<57000.)|(d.mjd>58000.)].copy()
    u=f.evaluate(a[statecols].to_numpy(float),tdb(d.mid.to_numpy()),observer(d.mid.to_numpy(),'W84'))[0]
    d['pra'],d['pdec']=lonlat(u)
    d['sig']=.93
    return d
def run(p=w):
    d=plan(p)
    print('exposures',len(d),flush=True)
    dest=p/'third.csv.gz'
    if not dest.exists():
        if (ROOT/'halt').exists():return
        b=nsc(query(d),timeout=255)
        if not b.startswith(b'mjd,ra,dec') or b.count(b'\n')>2999:raise ValueError(b[:70])
        write(dest,b)
    z=pd.read_csv(dest)
    print('rows',len(z),flush=True)
    if not len(z):return
    a=timed(z,d)
    m=d.set_index('expnum').loc[a.expnum]
    a['err']=AS*norm(vec(a.ra,a.dec)-vec(m.pra,m.pdec))
    print(a[['objectid','mjd','expnum','V','err','flags','fwhm']].sort_values('err').round(5).head(12).to_string(index=False))
    return a
if __name__=='__main__':run()
