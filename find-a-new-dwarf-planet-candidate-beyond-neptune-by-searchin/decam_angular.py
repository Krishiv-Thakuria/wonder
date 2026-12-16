"""Find single-night entries with significant catalog proper motion, independent of filter sequence."""
from north_fields import *
import argparse,time,requests
work=ROOT/'angular'
bands=['g','r','i','z','vr']
def query(ra,dec,r):
    cols=','.join(k+h for k in bands for h in ('mag','err','rms'))
    return ('select id,ra,dec,mjd,pmra,pmdec,pmraerr,pmdecerr,raerr,decerr,deltamjd,ndet,nphot,flags,asemi,bsemi,fwhm,class_star,'+cols+
      f' from nsc_dr2.object where q3c_radial_query(ra,dec,{ra:.7f},{dec:.7f},{r:.6f}) '
      'and ndet between 2 and 44 and deltamjd between .004 and .355 and flags<=3 and nphot>=2 and fwhm between .42 and 2.54 '
      'and bsemi>.55*asemi and pmra between -52000000 and 52000000 and pmdec between -52000000 and 52000000 '
      'and pmraerr between 10 and 27000000 and pmdecerr between 10 and 27000000 '
      'and pmra*pmra+pmdec*pmdec>1.55*(pmraerr*pmraerr+pmdecerr*pmdecerr) '
      'and least(gmag,rmag,imag,zmag,vrmag) between 15.5 and 24.1 and least(gerr,rerr,ierr,zerr,vrerr) between .0001 and .222 limit 70000')
def field(i,ra,dec,r):
    dest=work/f'{i:04d}'
    dest.mkdir(exist_ok=True,parents=True)
    p=dest/'raw.csv.gz'
    if not p.exists():
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        print('region',i,ra,dec,r,flush=True)
        q=query(ra,dec,r)
        raw=nsc(q,timeout=240)
        if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=70000:raise ValueError((raw[:90],raw.count(b'\n')))
        write(p,raw)
    z=pd.read_csv(p)
    print(i,'entries',len(z),'dates',z.mjd.astype(int).nunique(),'bytes',p.stat().st_size,flush=True)
    return z
if __name__=='__main__':field(0,173.,-4.6,3.9)
