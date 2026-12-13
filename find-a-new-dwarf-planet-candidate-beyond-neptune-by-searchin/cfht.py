"""Independent measurement of the search field posted by GlimmerTrace.
https://www.rubin.community/t/13108/2 . No measured CFHT positions supplied.
"""
import time,requests
from sky import DATA
from astropy.io import fits

ids=[1938240,1938241,1938242,1938250]
field=(243.2564,-8.4517)
host='https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca'

def fetch(exp,center=field,radius=.058):
    path=DATA/f'{exp}p.fits'
    if not path.exists():
        params={'ID':f'cadc:CFHT/{exp}p.fits.fz','CIRCLE':'%.8f %.8f %.7f'%(*center,radius)}
        r=requests.get(host+'/caom2ops/sync',params=params,timeout=180)
        r.raise_for_status()
        if r.content[:6]!=b'SIMPLE': raise ValueError(r.content[:300])
        path.write_bytes(r.content)
        time.sleep(2)
    return path

if __name__=='__main__':
    for exp in ids:
        with fits.open(fetch(exp)) as hd:
            hd.info()
            for h in hd:
                print(h.name,[h.header.get(k) for k in ('MJD-OBS','EXPTIME','FILTER','PHOT_C','MAGZERO','CRVAL1','CRVAL2','CTYPE1')])
