"""Public ZTF image cutouts along supplied ephemerides from IRSA IBE."""
from survey_api import ROOT,write
import requests,hashlib,time,io,gzip
import numpy as np,pandas as pd
from astropy.table import Table
from astropy.io import fits
from astropy.wcs import WCS
from pathlib import Path

folder=ROOT/'irsa'
server='https://irsa.ipac.caltech.edu/ibe/'
saved=Path('measurements')


def fetch(url,params):
    path=folder/(hashlib.sha256((url+str(params)).encode()).hexdigest()[:23]+'.gz')
    if not path.exists():
        if (ROOT/'halt').exists() or (folder/'stop').exists():raise RuntimeError('paused')
        folder.mkdir(exist_ok=True,parents=True)
        r=requests.get(url,params=params,timeout=(23,120))
        if not r.ok:print(r.status_code,r.content[:290],flush=True)
        r.raise_for_status()
        if r.content.lstrip().startswith(b'<') or len(r.content)>6e6:raise ValueError(r.content[:180])
        write(path,r.content)
        time.sleep(8)
    return gzip.open(path,'rb').read()


def meta(ra,dec,start,end,width):
    where=f'infobits < 33554432 AND obsjd BETWEEN {start+2400000.5} AND {end+2400000.5}'
    a=fetch(server+'search/ztf/products/sci',dict(POS=f'{ra:.6f},{dec:.6f}',SIZE=width,WHERE=where))
    d=Table.read(a.decode().splitlines(),format='ascii.ipac').to_pandas()
    return d


def filename(x):
    t=str(x.filefracday)
    return f'{t[:4]}/{t[4:8]}/{t[8:]}/ztf_{t}_{x.field:06d}_{x.filtercode}_c{x.ccdid:02d}_{x.imgtypecode}_q{x.qid}_sciimg.fits'


def cut(x,ra,dec,size=98):
    return fetch(server+'data/ztf/products/sci/'+filename(x),dict(center=f'{ra:.7f},{dec:.7f}',size=f'{size}arcsec',gzip='false'))


if __name__=='__main__':
    d=meta(60.15,27.1,58390,58555,2.52)
    print(len(d),list(d),flush=True)
    print(d.head(1).to_string(index=False),flush=True)
