"""Read the public NSC DR1 tracklets distributed by Fasbender et al."""
from survey_api import ROOT
from astropy.io import fits
from pathlib import Path
import requests,hashlib,zipfile,numpy as np,pandas as pd,io
url='https://5e97897d-80b6-4bd2-afc2-7e0726df268c.filesusr.com/archives/a78402_52f40f2e18124d75a033170ab0bb5b05.zip?dn=tracklets2.zip'
folder=ROOT/'canfind'
def download():
    folder.mkdir(exist_ok=True,parents=True)
    p=folder/'tracklets2.zip'
    if not p.exists():
        t=p.with_suffix('.part')
        with requests.get(url,stream=True,timeout=(30,120)) as r:
            r.raise_for_status()
            print('length',r.headers.get('Content-Length'),flush=True)
            with t.open('wb') as f:
                for k in r.iter_content(262144):
                    if (ROOT/'halt').exists() or (folder/'stop').exists():return
                    f.write(k)
                    if f.tell()>180000000:raise ValueError('check file size')
        if not zipfile.is_zipfile(t):raise ValueError('expected zip')
        t.replace(p)
    with p.open('rb') as f:print('sha256',hashlib.file_digest(f,'sha256').hexdigest(),flush=True)
    with zipfile.ZipFile(p) as z:
        print([(a.filename,a.file_size) for a in z.infolist()][:8])
    return p
def read():
    p=download()
    with p.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()=='f3d056539df3fd94bae09b7d7f0c4bd1109c4b8db4dd3dd7bddfef4a79fd0053'
    with zipfile.ZipFile(p) as z:
        with fits.open(io.BytesIO(z.read('tracklets2.fits'))) as h:
            d=h[1].data
            return pd.DataFrame({k.lower():np.asarray(d[k],dtype=d[k].dtype.newbyteorder('=')) for k in d.names})
if __name__=='__main__':download()
