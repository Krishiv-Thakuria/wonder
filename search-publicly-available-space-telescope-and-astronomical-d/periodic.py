"""Screen for trains of small events with a fast folding transform."""
import argparse
import ctypes
import time
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter
from scan import O, C, sample, read, mad

FOLD = O/'period'
FOLD.mkdir(exist_ok=True)
P0,P1=30,899     # four-minute bins, from 2 hours through 2.5 days
lib=ctypes.CDLL(str((O/"fold.so").resolve()))
array=np.ctypeslib.ndpointer
lib.search.argtypes=[array(dtype=np.float32,ndim=2,flags='C_CONTIGUOUS'),
                     ctypes.c_int,ctypes.c_int,ctypes.c_int,
                     array(dtype=np.float64,ndim=3,flags='C_CONTIGUOUS')]
lib.search.restype=None


def prepare(t,cad,ok,f,e):
    # Median over the nearest 61 *usable* cadences, with gaps omitted.
    flux,err=f[0,ok],e[0,ok]
    z=(median_filter(flux,61,mode="nearest")-flux)/err
    z=np.clip(z/max(1,mad(z)),-5,5)
    idx=cad[ok]-cad[0]
    n=cad[-1]-cad[0]+1
    assert np.all(np.diff(cad)>0) and n<100000
    x=np.zeros(((n+1)//2,2),dtype=np.float32)
    np.add.at(x[:,0],idx//2,z)
    np.add.at(x[:,1],idx//2,1)
    return x


def fold(x,p0=P0,p1=P1):
    r=np.zeros((p1-p0+1,2,5))
    lib.search(x,len(x),p0,p1,r)
    return r


def run(path):
    meta,t,cad,ok,f,e=read(path)
    if ok.sum()<500: return np.zeros((P1-P0+1,2,5))
    return fold(prepare(t,cad,ok,f,e))


def report(data):
    rows=[]
    for obs in data.itertuples():
        path=FOLD/(obs.product+'.npy')
        if not path.exists(): continue
        r=np.load(path)
        for side in [0,1]:
            i=r[:,side,0].argmax()
            score,p,j,k,n=r[i,side]
            rows.append(dict(tic=obs.tic,sector=obs.sector,sign=1-side*2,score=score,
                             period=p/360,phase_bin=j,bins=k,n=n))
    d=pd.DataFrame(rows)
    d.to_csv(O/'periods.csv',index=False)
    if len(d):
        print(len(d)//2,"curves")
        print(d.groupby('sign').score.describe().round(3))
        print(d.nlargest(6,'score').round(5).to_string(index=False))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument('--watch',action='store_true')
    ap.add_argument('--summarize',action='store_true')
    args=ap.parse_args()
    data=sample()
    if not args.summarize:
        start=time.time()
        for i,name in enumerate(data['product']):
            out=FOLD/(name+'.npy')
            path=C/'lc'/name
            if out.exists(): continue
            while args.watch and not path.exists():
                time.sleep(8)
            if path.exists():
                tmp=out.with_suffix('.tmp')
                with tmp.open('wb') as h: np.save(h,run(path))
                tmp.replace(out)
                if (i+1)%100==0: print(i+1,round(time.time()-start,1),flush=True)
    report(data)
