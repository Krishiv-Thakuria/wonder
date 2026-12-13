"""Download withheld Rubin alert cutouts from the Fink broker."""
from sky import DATA
import requests,time
from astropy.io import fits

alerts=['170507921720868918','170525486288470420']
dates=['2026-06-08T03:51:48.975','2026-06-12T05:53:52.349']

def get_stamp(alert,kind='Difference'):
    path=DATA/f'{alert}_{kind}.fits'
    if not path.exists():
        r=requests.post('https://api.lsst.fink-portal.org/api/v1/cutouts',
                        json={'diaSourceId':str(alert),'kind':kind,'output-format':'FITS'},timeout=90)
        r.raise_for_status()
        if not r.content.startswith((b'SIMPLE',b'\x1f\x8b')): raise ValueError(r.content[:300])
        path.write_bytes(r.content)
        time.sleep(2)
    return path

if __name__=='__main__':
    for alert in alerts:
        with fits.open(get_stamp(alert)) as hd:
            hd.info()
