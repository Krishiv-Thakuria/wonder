"""Download limited CFHT MegaPrime footprints for an unseeded moving-source search."""
from sky import DATA
from cfht import host
from astropy.io import fits
import requests,hashlib,time,json,argparse

ROOT=DATA/'blind'
# Each field uses fixed sky coordinates across the listed exposures.
may21=[2615328,2615360,2615366,2616417,2616423,2616429,2615567,2615688,2615913,2616173]
may14=[1716711,1716723,1716724,1717102,1717113,1717124,1716965]
apr14=[1704845,1704858,1704871,1705890,1705905,1705920,1705709,1705710]
fields={
    'north21':(241.345,-5.465,.19,may21),
    'west14':(232.655,-12.165,.20,may14),
    'east14':(238.260,-11.796,.20,apr14),
}
def fetch(key,exp,limit=1_800_000_000):
    ra,dec,radius,ids=fields[key]
    folder=ROOT/key
    folder.mkdir(parents=True,exist_ok=True)
    dst=folder/f'{exp}p.fits'
    if dst.exists():return dst
    part=dst.with_suffix('.part')
    params={'ID':f'cadc:CFHT/{exp}p.fits.fz','CIRCLE':f'{ra:.8f} {dec:.8f} {radius:.7f}'}
    start=time.monotonic()
    print(time.ctime(),key,exp,'request',flush=True)
    try:
        with requests.get(host+'/caom2ops/sync',params=params,stream=True,timeout=(30,320)) as r:
            r.raise_for_status()
            dig=hashlib.sha256()
            with part.open('wb') as f:
                for chunk in r.iter_content(262144):
                    if f.tell()==0 and not chunk.startswith(b'SIMPLE'):raise ValueError('invalid FITS')
                    f.write(chunk)
                    dig.update(chunk)
                    if f.tell()>limit:raise ValueError('unexpected file size')
        with fits.open(part,memmap=True) as hd:
            images=[(h.name,h.shape) for h in hd if h.is_image and len(h.shape)==2]
            if not images:raise ValueError('empty footprint')
        part.replace(dst)
        dst.with_suffix('.json').write_text(json.dumps(dict(id=exp,parameters=params,
            sha256=dig.hexdigest(),size=dst.stat().st_size,ccds=images),indent=2))
        print(time.ctime(),key,exp,len(images),'chips',round(dst.stat().st_size/1e6,1),
              'MB',round(time.monotonic()-start,1),'s',flush=True)
        return dst
    finally:
        if part.exists():part.unlink()
        time.sleep(5)

def ephemerides():
    from fetch import sources
    import subprocess
    DATA.mkdir(exist_ok=True,parents=True)
    for name in ['de440s.bsp','ObsCodes.html']:
        p=DATA/name
        if not p.exists():
            tmp=p.with_suffix('.part')
            subprocess.run(['curl','-fLSs','--retry','2',sources[name],'-o',tmp],check=True)
            tmp.replace(p)

def download(keys,cap=5600):
    ephemerides()
    for key in keys:
        for exp in fields[key][3]:
            if sum(p.stat().st_size for p in ROOT.glob('*/*.fits'))>cap*1e6:
                print('local FITS budget reached',flush=True)
                return
            try:fetch(key,exp)
            except Exception as exc:
                print(key,exp,'unavailable',type(exc).__name__,str(exc)[:100],flush=True)
                time.sleep(12)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',choices=list(fields))
    p.add_argument('--cap',type=float,default=5600)
    opt=p.parse_args()
    download(opt.fields,opt.cap)
