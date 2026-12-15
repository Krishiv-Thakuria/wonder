"""Obtain local photometric reference sources for the deep DECam chip checks."""
from reflex_mosaic import *
from skymapper import cone,file
from skymapper import get as tap
def photometry(p):
    a=pd.read_csv(p.with_suffix('.csv'))
    for r in a.itertuples():
        if (ROOT/'halt').exists() or (dest/'stop').exists():return
        b=r.filter.lower()
        sql=('SELECT id,ra,dec,ndet,deltamjd,flags,class_star,fwhm,asemi,bsemi,'+b+'mag,'+b+'err,'+b+'rms FROM ext.nsc_dr2 WHERE '
             +cone(r.ra,r.dec,.0096,'ra','dec')+f' AND {b}mag BETWEEN 15.2 AND 24.8')
        cached=file(sql).exists()
        z=tap(sql)
        z.to_csv(folder/(r.key+'-stars.csv'),index=False)
        print(r.key,len(z),flush=True)
        if not cached:time.sleep(76)
if __name__=='__main__':photometry(folder/'12-890766.npz')
