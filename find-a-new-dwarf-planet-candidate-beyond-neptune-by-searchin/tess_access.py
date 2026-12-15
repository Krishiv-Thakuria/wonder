"""Retrieve sector lists and bounded TESSCut image series from MAST."""
from survey_api import ROOT
from astropy.io import fits
from pathlib import Path
import numpy as np
import time,requests,zipfile,hashlib,io,json,argparse,gzip

base=ROOT/'tess'
url='https://mast.stsci.edu/tesscut/api/v0.1/'


def paused():
    return (ROOT/'halt').exists() or (base/'stop').exists()


def sectors(ra,dec):
    base.mkdir(exist_ok=True,parents=True)
    p=base/f'{ra:.5f}_{dec:.5f}.json'
    if not p.exists():
        if paused():raise RuntimeError('paused')
        r=requests.get(url+'sector',params={'ra':ra,'dec':dec},timeout=(25,65))
        r.raise_for_status()
        if 'results' not in r.json():raise ValueError(r.text[:100])
        p.write_bytes(r.content)
        time.sleep(3)
    return json.loads(p.read_bytes())['results']


def cut(ra,dec,sector,nx,ny):
    base.mkdir(exist_ok=True,parents=True)
    p=base/f's{sector:03d}_{ra:.5f}_{dec:.5f}_{nx}x{ny}.zip'
    packed=p.with_suffix('.zip.gz')
    if not p.exists() and not packed.exists():
        if paused():raise RuntimeError('paused')
        temp=p.with_suffix('.part')
        init=time.monotonic()
        with requests.get(url+'astrocut',params={'ra':ra,'dec':dec,'x':nx,'y':ny,'units':'px','sector':sector},
                          timeout=(25,340),stream=True) as r:
            r.raise_for_status()
            with temp.open('wb') as fp:
                for b in r.iter_content(131072):
                    if paused() or fp.tell()+len(b)>235000000:raise ValueError('capacity limit')
                    fp.write(b)
        if not zipfile.is_zipfile(temp):raise ValueError('TESSCut did not return an image archive')
        with zipfile.ZipFile(temp) as z:
            if z.testzip() is not None:raise IOError('invalid archive')
        temp.replace(p)
        print('bytes',p.stat().st_size,'seconds',time.monotonic()-init,flush=True)
    src=p if p.exists() else io.BytesIO(gzip.decompress(packed.read_bytes()))
    with zipfile.ZipFile(src) as z:
        names=[k for k in z.namelist() if k.endswith('.fits')]
        if len(names)!=1 or z.getinfo(names[0]).file_size>435000000:raise ValueError(names)
        return z.read(names[0])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--cut',nargs=5)
    a=p.parse_args()
    if a.cut:
        ra,dec,s,x,y=a.cut
        data=cut(float(ra),float(dec),int(s),int(x),int(y))
        print('sha256',hashlib.sha256(data).hexdigest())
        with fits.open(io.BytesIO(data)) as f:
            print(f[0].header.get('SECTOR'),f[1].data.names)
            print(f[1].data['FLUX'].shape,np.nanpercentile(f[1].data['TIME'],[0,50,100]))
    else:
        for ra,dec in [(25.72,-2.04),(57.54,7.75),(121.48,-15.74),(249.50,-31.83),(155.82,-11.08)]:
            if paused():break
            print(ra,dec,sectors(ra,dec),flush=True)
