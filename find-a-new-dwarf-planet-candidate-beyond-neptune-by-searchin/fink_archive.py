"""Small, throttled Rubin cone sample from the public Fink broker."""
from sky import DATA
import requests,time,json,gzip,argparse,os
import numpy as np
ROOT=DATA/'fink'
url='https://api.lsst.fink-portal.org/api/v1/conesearch'
cols='r:diaObjectId,r:diaSourceId,r:ra,r:dec,r:midpointMjdTai,r:psfFlux,r:psfFluxErr,r:band,r:ssObjectId,f:firstDiaSourceMjdTaiFink'
# Field zero includes the two known alert positions used for RL00js0.
# Next, X05 fields with repeated nights in the MPC isolated observations,
# then a grid within and around the ecliptic. Units are degrees.
pilot=[(248.9,-14.63),(150.1,2.1),(186.7,8.1),(202.,-10.),(140.,-12.),
       (142.,8.),(140.,14.),(252.,-31.9),(246.7,-14.63),(251.1,-14.63),
       (248.9,-16.65),(248.9,-12.61),(222.,-15.),(264.,-23.),(299.,-20.),
       (335.,-10.),(345.,-6.),(18.,6.)]

def ecliptic(ra):
    return np.rad2deg(np.arctan(np.tan(np.deg2rad(23.439))*np.sin(np.deg2rad(ra))))
def cones():
    box=list(pilot)
    for k,offset in enumerate([0.,-6.,6.,-12.]):
        for j in range(18):
            ra=(173.+j*10.+k*2.5)%360
            dec=round(ecliptic(ra)+offset,3)
            if all(np.hypot((ra-p)*np.cos(np.deg2rad(dec)),dec-q)>2.1 for p,q in box):
                box.append((ra,dec))
    return box

def path(ra,dec,radius=4320):
    return ROOT/f'{ra:.3f}_{dec:+.3f}_{radius}.json.gz'

def fetch(ra,dec,radius=4320):
    dst=path(ra,dec,radius)
    ROOT.mkdir(exist_ok=True)
    if dst.exists():return
    params=dict(ra=str(ra),dec=str(dec),radius=str(radius),columns=cols)
    start=time.monotonic()
    print(time.ctime(),'query',ra,dec,radius,flush=True)
    with requests.post(url,json=params,stream=True,timeout=(25,140)) as r:
        r.raise_for_status()
        a=bytearray()
        for b in r.iter_content(131072):
            a.extend(b)
            if len(a)>24_000_000:raise ValueError('large response, skipping')
    if not a.startswith(b'['):raise ValueError('unexpected response')
    data=json.loads(a)
    if len(data) and not set(cols.split(',')).issubset(data[0]):raise ValueError('missing columns')
    tmp=dst.with_suffix('.part')
    tmp.write_bytes(gzip.compress(a,compresslevel=4))
    tmp.replace(dst)
    times=np.array([p['r:midpointMjdTai'] for p in data],float)
    print(time.ctime(),dst.name,'records',len(data),'nights',len(np.unique(times.astype(int))),
          'last sep',round(data[-1]['v:separation_degree'],4) if data else '-',
          'elapsed',round(time.monotonic()-start,1),flush=True)

def run(start,stop,delay=30,minutes=120):
    deadline=time.monotonic()+minutes*60
    fails=0
    for i,(ra,dec) in enumerate(cones()):
        if not start<=i<stop or path(ra,dec).exists():continue
        if time.monotonic()>deadline:break
        if sum(p.stat().st_size for p in ROOT.glob('*.json.gz'))>800_000_000:break
        try:
            fetch(ra,dec)
            fails=0
        except requests.HTTPError as e:
            print(i,'status',e.response.status_code,flush=True)
            if e.response.status_code in [403,429]:break
            fails+=1
        except (requests.RequestException,ValueError) as e:
            print(i,type(e).__name__,str(e)[:80],flush=True)
            fails+=1
        if fails>2:break
        time.sleep(max(20,delay)+fails*40)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=len(cones()))
    p.add_argument('--minutes',type=float,default=120)
    a=p.parse_args()
    run(a.start,a.stop,minutes=a.minutes)
