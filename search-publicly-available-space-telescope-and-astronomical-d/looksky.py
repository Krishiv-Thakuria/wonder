"""Identify possible moving point sources. Check positions against Horizons separately."""
from common import C,fetch
from field import target
from download import lightcurve
from astropy.io import fits
from astropy.time import Time
import numpy as np


def identify(tic,s,btjd,radius=.08,site='@tess'):
    row=target(tic,s)
    with fits.open(lightcurve(row['product'])) as h:
        d=h[1].data
        i=np.nanargmin(abs(d['TIME']-btjd))
        jd=Time(d['TIME'][i]-d['TIMECORR'][i]+2457000,format='jd',scale='tdb').utc.jd
    params={'-ra':row.RA_ICRS,'-dec':row.DE_ICRS,'-rd':radius,'-ep':jd,
            '-observer':site,'-mime':'text','-output':'all','-filter':120}
    path=fetch(C/f'sky/{tic}-{int(btjd*1000)}-{site}.txt',
       'https://ssp.imcce.fr/webservices/skybot/api/conesearch.php',params=params,interval=3.)
    text=path.read_text()
    if not text.startswith('# Flag: 1'):print(text[:200])
    for line in text.splitlines()[3:]:
        z=[x.strip() for x in line.split('|')]
        if len(z)>8 and float(z[5])<20:print(' '.join(z[:10]))
    return text


MORE=[(54837553,91,11726,'Edgerton'),(119176451,91,3366,'Gödel'),(1817452794,94,945,'Barcelona')]


if __name__=='__main__':
    import sys
    from movers import main
    if '--lookup' in sys.argv:
        for (tic,s,n,label),time in zip(MORE,[3790.349,3779.99508,3862.7165]):
            identify(tic,s,time)
    main(MORE,'more_tracks','more_flux','Three asteroid crossings inside the dip sample')
