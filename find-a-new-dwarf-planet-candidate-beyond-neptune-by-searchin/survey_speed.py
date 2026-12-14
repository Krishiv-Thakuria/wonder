"""Check the optional sky-coordinate lookup and precompute disjoint blocks."""
import argparse,ctypes as ct,hashlib,json,subprocess,time,tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pandas as pd,numpy as np
from survey_chunks import compile_range,match
from survey_api import ROOT
from survey_match import coordinates
from survey_download import fields
import survey_dense as dense


def indexed(path):
    subprocess.run(['c++','-DVISIT_BINS','-O3','-std=c++17','-shared','-fPIC','survey_quad.cpp','-o',str(path)],check=True)
    f=ct.CDLL(str(path.resolve())).quad_range
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double,ct.c_int,ct.c_int]
    f.restype=ct.c_int
    return f


def compare(tmp,f,p):
    ref=compile_range(tmp/'reference.so')
    for lo in [12000,54000,144000,264000,336000,396000]:
        if lo>=len(p):continue
        path=tmp/'test.csv'
        # Select exactly one complete visit at each probe.
        start=np.searchsorted(p[:,0],p[lo,0])
        t=time.monotonic()
        n=match(ref,p,path,int(start),int(start)+1)
        old=path.read_bytes()
        mid=time.monotonic()
        m=match(f,p,path,int(start),int(start)+1)
        print('probe',lo,n,'seconds',round(mid-t,3),round(time.monotonic()-mid,3),flush=True)
        assert m==n and old==path.read_bytes()


def run(a):
    dense.tile=28
    dense.dest=ROOT/'dense28'
    dense.center=dict(fields())[28][:2]
    d=dense.select(dense.load(),'z')
    p=coordinates(d,dense.center)
    order=np.lexsort((p[:,1],p[:,0]))
    p=np.ascontiguousarray(p[order])
    h=hashlib.sha256(Path('survey_quad.cpp').read_bytes())
    h.update(p)
    h.update('\n'.join(d.id.values[order]).encode())
    folder=ROOT/'blocks28'/'z'/(h.hexdigest()[:16]+'-6000')
    folder.mkdir(exist_ok=True,parents=True)
    f=indexed(folder/'bins.so')
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        compare(Path(tmp),f,p)
    if not a.jobs:return
    # Only run as a lead-in while the main search is busy with gri.
    # The first three most expensive blocks belong to the main search.
    def cost(lo):
        return (np.searchsorted(p[:,0],p[lo:lo+6000,0]+130)-np.arange(lo,min(len(p),lo+6000))).sum()
    starts=sorted(range(0,len(p),6000),key=cost,reverse=True)[3:]
    def one(lo):
        if (dense.dest/'gri.json').exists() or (ROOT/'halt').exists():return
        name=f'block-{lo:07d}'
        dest=folder/(name+'.csv')
        if dest.with_suffix('.json').exists():return
        t=time.monotonic()
        # Use a separate directory. Move a completed pair only while
        # there is no other writer processing z.
        with tempfile.TemporaryDirectory(dir=folder) as tmp:
            out=Path(tmp)/(name+'.csv')
            n=match(f,p,out,lo,min(len(p),lo+6000))
            if (dense.dest/'gri.json').exists():return
            stats=out.with_suffix('.json')
            stats.write_text(json.dumps(n))
            out.replace(dest)
            stats.replace(dest.with_suffix('.json'))
        print('precomputed',lo,n,'seconds',round(time.monotonic()-t,1),flush=True)
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        list(pool.map(one,starts))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=0)
    run(p.parse_args())
