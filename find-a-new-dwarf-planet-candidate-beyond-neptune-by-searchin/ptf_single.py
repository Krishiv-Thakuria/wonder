"""Recover short-lived light curve entries across the full time span of PTF."""
from ptf_fields import *

def light(x,y,r):
    s=f"""SELECT oid,sid,s_ra,s_dec,ra,dec,nobs,transient_flag,mag_auto,magerr_auto,fid,flags,
    obsmjd,ccdid,ptffield,fwhm_image,sextractor FROM ptf_lightcurves
    WHERE {cone(x,y,r)} AND nobs<=6 AND transient_flag=1 AND magerr_auto BETWEEN .001 AND .26"""
    return query(s)

def inspect():
    a=light(24.915,-3.857,.225)
    print('count',len(a),'groups',a.oid.nunique(),'single',sum(a.nobs==1),'dates',a.obsmjd.astype(int).nunique(),flush=True)
    print(a.head(2).to_string(index=False),flush=True)
    if len(a):
        t,i=np.unique(a.obsmjd,return_inverse=True)
        p=coordinates('Eris',t+30/86400.)
        a['gap']=AS*norm(vec(a.s_ra,a.s_dec)-p[i])
        b=a[a.gap<2.]
        print('matches',len(b),'dates',b.obsmjd.astype(int).nunique(),flush=True)
        print(b[['sid','s_ra','s_dec','mag_auto','nobs','obsmjd','gap']].round(5).head().to_string(index=False),flush=True)

if __name__=='__main__':inspect()
