"""Request independent deep reference images, which may include diluted moving flux."""
from sky import DATA
from astropy.io import fits
import requests,time
def reference(tag,ra,dec,layer='ls-dr10',bands='griz',size=240):
    dest=DATA/f'{tag}-{layer}-reference.fits'
    if not dest.exists():
        r=requests.get('https://www.legacysurvey.org/viewer/fits-cutout',params=dict(ra=ra,dec=dec,layer=layer,pixscale=.262,size=size,bands=bands),timeout=150)
        if not r.content.startswith(b'SIMPLE'): raise ValueError((r.status_code,r.content[:250]))
        dest.write_bytes(r.content)
        time.sleep(3)
    return dest
if __name__=='__main__':
    for key,ra,dec in [('cfht23',247.03182,-12.82078),('cfht16',243.239157,-8.43211)]:
        with fits.open(reference(key,ra,dec)) as h: h.info()
