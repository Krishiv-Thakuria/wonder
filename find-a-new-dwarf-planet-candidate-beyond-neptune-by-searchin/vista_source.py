"""Inspect single-stack VIRCAM CASU source products at W91."""
from vista_plan import *
import requests,io,hashlib,gzip
from astropy.io import fits
from survey_api import write
def fetch(r):
    name=r.dp_id
    if not name.startswith('ADP.') or not all(c.isalnum() or c in ':-.' for c in name):raise ValueError(name)
    p=home/'sources'/(name.replace(':','_')+'.fits.gz')
    if not p.exists():
        if (ROOT/'halt').exists() or (home/'stop').exists():raise RuntimeError('paused')
        if sum(t.stat().st_size for t in p.parent.glob('*.fits.gz'))>190000000:raise RuntimeError('cache cap')
        if r.access_estsize>46000:raise ValueError('large product')
        t=time.monotonic()
        url='https://dataportal.eso.org/dataPortal/file/'+name
        with requests.get(url,stream=True,timeout=(20,160)) as res:
            res.raise_for_status()
            buf=bytearray()
            for c in res.iter_content(131072):
                buf.extend(c)
                if len(buf)>52e6:raise ValueError('size')
        if not buf.startswith(b'SIMPLE  =') or len(buf)%2880:raise ValueError(buf[:75])
        with fits.open(io.BytesIO(buf)) as f:assert len(f)>1
        write(p,buf)
        print('fetched',name,len(buf),round(time.monotonic()-t,1),flush=True)
    return gzip.open(p,'rb').read()
def show(i):
    a=lists().iloc[i]
    raw=fetch(a)
    print('sha',hashlib.sha256(raw).hexdigest())
    with fits.open(io.BytesIO(raw)) as f:
        print(len(f),[len(h.data) if h.data is not None else 0 for h in f][:18])
        print(f[1].columns.names)
        for j in [0,1]:
            h=f[j].header
            print('meta',j,[(k,h[k]) for k in ['DATE-OBS','MJD-OBS','MJD-END','EXPTIME','PRODCATG','FILTER','MAGZPT','MAGZP','PHOTZP','TEXPTIME','APCOR3','APCOR2','SEEING','FWHM','TEXP','CTYPE1','TCTYP1','REFPUB','EXTINCT','ESO TEL AIRM START','ESO TEL AIRM END'] if k in h])
            print([(k,h[k]) for k in h if 'CALIB' in k or 'MAG' in k or 'AIRM' in k][:12])
        print(str(f[1].data[0])[:570])
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('row',type=int)
    show(p.parse_args().row)
