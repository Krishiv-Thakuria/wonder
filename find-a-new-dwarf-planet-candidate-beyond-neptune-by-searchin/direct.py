"""Use the viewer's public single-detector FITS downloads for missed epochs."""
import requests,numpy as np,pandas as pd,time
from astropy.io import fits
from sky import DATA
from follow import orbit
from decam_measure import measure
from pathlib import Path
from types import SimpleNamespace

def get(exp,chip):
    name=f'decam-{exp}-{chip}'
    p=DATA/(name+'.full.fits')
    if not p.exists():
        url='https://www.legacysurvey.org/viewer/image-data/ls-dr10/'+name
        r=requests.get(url,timeout=180)
        r.raise_for_status()
        if not r.content.startswith((b'SIMPLE',b'\x1f\x8b')):raise ValueError(r.content[:80])
        p.write_bytes(r.content)
        time.sleep(10)
    with fits.open(p) as hd:
        h=next(a for a in hd if a.is_image and len(a.shape)==2)
        head=hd[0].header
        band=head.get('FILTER',h.header.get('FILTER','')).split(' ')[0]
        start=head.get('MJD-OBS',h.header.get('MJD-OBS'))
        exposure=head.get('EXPTIME',h.header.get('EXPTIME'))
        dest=DATA/(name+'.target-legacy.fits')
        if not dest.exists():
            fits.PrimaryHDU(h.data,header=h.header).writeto(dest,output_verify='silentfix')
        print(name,h.shape,band,start,exposure,flush=True)
        return name,band,start,exposure,dest

def run():
    f=orbit()
    d=pd.read_csv(DATA/'verification.csv')
    d=d[d.sep<.001].copy()
    d['order']=np.where(d.exp==828155,0,np.where(d.band=='i',1,2))
    rows=[]
    for r in d.sort_values('order').itertuples():
        try:
            name,band,start,exposure,dest=get(r.exp,r.chip)
            t=start+exposure/172800. if start is not None else r.mjd
            if abs(t-r.mjd)>.003:raise ValueError('time mismatch')
            rd,cov,_=f.predict([t],'W84')
            obj=SimpleNamespace(id=name,band=band or r.band,mjd=t,pred_ra=rd[0,0],pred_dec=rd[0,1],
                                exposure=exposure or r.exptime,sigmax=np.sqrt(np.linalg.eigvalsh(cov).max()))
            q=measure(obj,filename=dest)
            rows.append(q)
            pd.DataFrame(rows).to_csv(DATA/'detectors.csv',index=False)
        except Exception as e:print('skipped',r.exp,repr(e)[:180],flush=True)
if __name__=='__main__':run()
