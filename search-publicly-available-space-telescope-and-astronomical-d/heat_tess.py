"""Independent time sampling around the variable J025259+094412."""
import io,json,zipfile
from astropy.io import fits
from heat_control import RA,DEC
from heat_data import *
ROOT='https://mast.stsci.edu/tesscut/api/v0.1/'


def sectors():
    return [int(a['sector']) for a in json.loads(fetch(DIR/'sector.json',ROOT+'sector',
        params={'ra':RA,'dec':DEC}).read_text())['results']]


def aperture(s):
    p=DIR/f's{s}.fits'
    if not p.exists():
        z=fetch(DIR/f's{s}.zip',ROOT+'astrocut',params={'ra':RA,'dec':DEC,'x':13,'y':13,'sector':s},interval=3)
        with zipfile.ZipFile(z) as tar:
            files=[f for f in tar.infolist() if f.filename.endswith('.fits')]
            assert len(files)==1 and files[0].file_size<150_000_000
            b=tar.read(files[0])
            with fits.open(io.BytesIO(b)) as src:
                assert src[1].data['FLUX'].shape[1:]==(13,13)
            p.write_bytes(b)
    return p


if __name__=='__main__':
    for s in sorted(sectors(),reverse=True):
        print('getting',s,flush=True)
        f=aperture(s)
        with fits.open(f) as a:print(s,len(a[1].data),np.nanpercentile(a[1].data['TIME'],[0,100])+56999.5,flush=True)
