"""Test the conditional next-season locus against NSC, including neighboring persistent IDs."""
from decam_mayfuture import *
from decam_colorid import measure
from scipy.spatial import cKDTree
def query(x):
    ra=x.pra.mean()
    dec=x.pdec.mean()
    rad=(3.65*x.major.max()+15.)/3600.
    return ('select id,ra,dec,mjd,ndet,nphot,deltamjd,rmag,rerr,flags,fwhm,asemi,bsemi from nsc_dr2.object where '
            f'q3c_radial_query(ra,dec,{ra:.8f},{dec:.8f},{rad:.7f}) limit 48000')
def offsets(m,x,g):
    y=m.merge(x[['exposure','mid','expnum']],on='exposure')
    rd,cov,_=g.predict(y.mid.to_numpy(),'W84')
    from sky import basis
    dr=np.einsum('nij,nj->ni',basis(vec(*rd.T))[:,:2,:],vec(y.ra,y.dec)-vec(*rd.T))*AS
    eigen,axes=np.linalg.eigh(cov)
    err=np.einsum('nji,nj->ni',axes,dr)
    y['sigma']=norm(err/np.sqrt(eigen+.25**2))
    y['sep']=norm(dr)
    y['cross'],y['along']=err.T
    return y.sort_values('sigma')
def fetch():
    p=pd.read_csv(dest/'plan.csv')
    g=solution()
    for day in [56831,56814]:
        if (ROOT/'halt').exists() or (directory/'stop').exists():return
        x=p[p.day==day]
        w=dest/str(day)
        w.mkdir(exist_ok=True)
        f=w/'objects.csv.gz'
        if not f.exists():
            b=nsc(query(x),timeout=223)
            if not b.startswith(b'id,ra,dec') or b.count(b'\n')>=48000:raise ValueError(b[:125])
            write(f,b)
        d=pd.read_csv(f)
        y=d[(d.mjd-d.deltamjd<x.mjd.max()+.00002)&(d.mjd+d.deltamjd>x.mjd.min()-.00002)&(d.deltamjd<.5)]
        print(day,len(d),'short groups',len(y),flush=True)
        if not len(y):continue
        if len(y)>156:raise ValueError('split')
        raw=measure(y,w)
        if raw is None:return
        z=offsets(raw,x,g)
        print('observed',len(z),'in 4 sigma',sum(z.sigma<4))
        if len(z):print(z.nsmallest(8,'sigma')[['expnum','objectid','mag_auto','magerr_auto','sep','along','cross','sigma']].round(4).to_string(index=False),flush=True)
        if day==56831:time.sleep(69)
if __name__=='__main__':fetch()
