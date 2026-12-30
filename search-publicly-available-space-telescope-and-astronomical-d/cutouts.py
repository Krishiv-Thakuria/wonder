"""Retrieve public TESS full-frame cutouts at two displaced eclipse positions."""
from common import C,session
from astropy.io import fits
import zipfile,time,io,requests

URL='https://mast.stsci.edu/tesscut/api/v0.1/astrocut'
POS={872529354:(146.2674,-39.49157),22868366:(108.94096,-38.86276)}
EXTRA={872529354:[9,35,36,89,110,111],22868366:[7,110]}


def cutout(tic,sec):
    path=C/f'ffi/{tic}-{sec}.fits'
    if path.exists():return path
    path.parent.mkdir(exist_ok=True)
    ra,dec=POS[tic]
    q={'ra':ra,'dec':dec,'x':9,'y':9,'sector':sec}
    time.sleep(4)
    for attempt in range(3):
        try:
            r=session.get(URL,params=q,timeout=(15,170))
            r.raise_for_status()
            break
        except requests.RequestException:
            if attempt==2:raise
            time.sleep(10*(attempt+1))
    if not r.content.startswith(b'PK'):
        raise ValueError('Unexpected cutout response: '+r.text[:200])
    with zipfile.ZipFile(io.BytesIO(r.content)) as z:
        images=[f for f in z.infolist() if f.filename.endswith('.fits')]
        assert len(images)==1 and images[0].file_size<100_000_000
        data=z.read(images[0])
    with fits.open(io.BytesIO(data)) as h:
        assert h[1].data['FLUX'].shape[1:]==(9,9)
    tmp=path.with_suffix('.tmp')
    tmp.write_bytes(data)
    tmp.replace(path)
    return path


if __name__=='__main__':
    for tic,sectors in EXTRA.items():
        for s in sectors:
            print('requesting',tic,s,flush=True)
            try:print(cutout(tic,s),flush=True)
            except Exception as e:print(str(e)[:190],flush=True)
