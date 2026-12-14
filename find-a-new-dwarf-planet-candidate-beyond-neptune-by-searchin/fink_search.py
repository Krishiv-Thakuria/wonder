"""Search single detections from Fink/Rubin in one public cone at a time."""
import argparse,ctypes as ct,subprocess,time
import numpy as np,pandas as pd
from astropy.time import Time
from scipy.spatial import cKDTree
from sky import DATA,observer,basis,vec,AS,norm,tdb,dtype,unit,drift,SYSTEM,C,dot
from pixels import project
from fink_archive import cones,path,ROOT,json,gzip

def build():
    binary=DATA/'fink_triplets.so'
    subprocess.run(['c++','-std=c++17','-O3','-shared','-fPIC','fink_triplets.cpp','-o',binary],check=True)
    fn=ct.CDLL(str(binary.resolve())).triplets
    fn.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p]
    fn.restype=ct.c_int
    return fn

def read(p):
    with gzip.open(p) as f:raw=json.load(f)
    if not raw:return pd.DataFrame()
    d=pd.DataFrame(raw)
    d.columns=[x.split(':',1)[-1] for x in d.columns]
    pos=(d.psfFlux>0)&(d.psfFluxErr>0)&(d.ssObjectId==0)
    # The service returns a representative point per object. Keep the
    # cases in which this is the discovery epoch with no later report.
    pos&=(d.diaSourceId==d.diaObjectId)&(abs(d.midpointMjdTai-d.firstDiaSourceMjdTaiFink)<1.e-6)
    d=d[pos].copy()
    d['sn']=d.psfFlux/d.psfFluxErr
    d['mag']=31.4-2.5*np.log10(d.psfFlux)
    d['V']=d.mag+d.band.map({'u':-1.1,'g':-.45,'r':.32,'i':.58,'z':.72,'y':.75}).fillna(.2)
    d=d[(d.sn>4.9)&d.mag.between(17.,25.7)]
    d=d.drop_duplicates('diaSourceId').sort_values('midpointMjdTai',kind='stable').reset_index(drop=True)
    if len(d):d['mjd']=Time(d.midpointMjdTai.to_numpy(),format='mjd',scale='tai').utc.mjd
    return d

def coord(d,center):
    h=project(d[['ra','dec']].values,center)
    b=basis(vec(*center))
    o=observer(d.mjd.values,'X05',True)@b.T
    o[:,:2]*=AS
    return np.ascontiguousarray(np.column_stack([d.mjd,h,o,d.V]),dtype='f8')

def output(j,radius=4320):
    return ROOT/f'cone{j}_{radius}'

def search(j,fn,radius=4320):
    ra,dec=cones()[j]
    p=path(ra,dec,radius)
    dest=output(j,radius)
    dest.mkdir(parents=True,exist_ok=True)
    d=read(p)
    d.to_csv(dest/'alerts.csv',index=False)
    count=np.zeros(3,np.int64)
    result=dest/'triples.csv'
    begin=time.monotonic()
    if len(d):
        x=coord(d,(ra,dec))
        if len(x)>35000 or len(np.unique(x[:,0]))>1000:
            print('dense field, skip',j,len(x),len(np.unique(x[:,0])),flush=True)
            return
        err=fn(x.ctypes.data,len(x),str(result).encode(),count.ctypes.data)
        if err:raise ValueError(f'cone scan {err}')
        dates=np.unique(x[:,0].astype(int))
    else:
        result.write_text('i,j,k,z,miss\n')
        dates=[]
    print(time.ctime(),j,radius,'alerts',len(d),'nights',len(dates),'counts',count.tolist(),
          'seconds',round(time.monotonic()-begin,3),flush=True)
    (dest/'stats.json').write_text(json.dumps(dict(index=j,radius=radius,alerts=len(d),nights=len(dates),
        endpoints=int(count[0]),eligible=int(count[1]),triples=int(count[2]))))

def watch(wait=0):
    fn=build()
    end=time.monotonic()+wait
    failed=set()
    while True:
        for j,center in enumerate(cones()):
            for r in [4320,2700,1800]:
                if not path(*center,r).exists() or (j,r) in failed:continue
                dest=output(j,r)
                if (dest/'stats.json').exists():continue
                try:search(j,fn,r)
                except Exception as e:print('failed',j,r,repr(e)[:150],flush=True)
                if not (dest/'stats.json').exists():failed.add((j,r))
        if time.monotonic()>end:break
        time.sleep(30)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--wait',type=int,default=0)
    a=p.parse_args()
    watch(a.wait)
