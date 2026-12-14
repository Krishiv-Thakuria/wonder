"""Checkpoint long four-night searches, splitting only by the first exposure.

Only one driver per tile. Each worker uses the complete sorted input. Block
boundaries need not land on visit boundaries. The first index of a visit
determines the owner of all seeds starting anywhere in that visit.
"""
import argparse, ctypes as ct, hashlib, json, shutil, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import survey_dense as dense
from survey_api import ROOT
from survey_match import coordinates
from survey_download import fields


def compile_range(lib):
    subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC','survey_quad.cpp','-o',str(lib)],check=True)
    f=ct.CDLL(str(lib.resolve())).quad_range
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double,ct.c_int,ct.c_int]
    f.restype=ct.c_int
    return f


def match(f,p,path,lo,hi):
    tmp=path.with_suffix('.part')
    n=np.zeros(5,dtype='i8')
    code=f(p.ctypes.data,len(p),str(tmp).encode(),n.ctypes.data,130.,lo,hi)
    if code:raise RuntimeError((code,lo,hi,n))
    tmp.replace(path)
    return n.tolist()


def join(paths,out):
    tmp=out.with_suffix('.merging')
    with tmp.open('wb') as w:
        for i,path in enumerate(paths):
            with path.open('rb') as r:
                header=r.readline()
                if header!=b'i,j,k,l,g,w,rms,speed\n':raise ValueError(str(path))
                if i==0:w.write(header)
                shutil.copyfileobj(r,w)
    tmp.replace(out)


def compute(q,b,f,base,jobs,block):
    started=time.monotonic()
    a=dense.select(q,b)
    p=coordinates(a,dense.center)
    order=np.lexsort((p[:,1],p[:,0]))
    d=a.iloc[order].reset_index(drop=True)
    p=np.ascontiguousarray(p[order])
    h=hashlib.sha256(Path('survey_quad.cpp').read_bytes())
    h.update(p)
    h.update('\n'.join(d.id).encode())
    path=base/b/(h.hexdigest()[:16]+'-'+str(block))
    path.mkdir(exist_ok=True,parents=True)
    print('start',b,len(p),'visits',d.mjd.nunique(),'nights',d.mjd.astype(int).nunique(),
          'folder',path.name,flush=True)
    starts=list(range(0,len(p),block))
    def name(lo):return path/f'block-{lo:07d}.csv'
    def one(lo):
        target=name(lo)
        stats=target.with_suffix('.json')
        if stats.exists() and target.exists():return
        if (ROOT/'halt').exists():return
        start=time.monotonic()
        n=match(f,p,target,lo,min(lo+block,len(p)))
        tmp=stats.with_suffix('.part')
        tmp.write_text(json.dumps(n))
        tmp.replace(stats)
        print(b,lo,n,round(time.monotonic()-start,1),'s',len(list(path.glob('*.json'))),'/',len(starts),flush=True)
    # Give the blocks with the most available last observations priority.
    def cost(lo):
        return (np.searchsorted(p[:,0],p[lo:lo+block,0]+130)-np.arange(lo,min(len(p),lo+block))).sum()
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(one,sorted(starts,key=cost,reverse=True)))
    if (ROOT/'halt').exists():return
    n=np.sum([json.loads(name(lo).with_suffix('.json').read_text()) for lo in starts],axis=0)
    out=dense.dest/(b+'.csv')
    stats=out.with_suffix('.json')
    if out.exists() and not stats.exists() and not out.with_suffix('.prior').exists():
        out.rename(out.with_suffix('.prior'))
    stats.unlink(missing_ok=True)
    join([name(lo) for lo in starts],out)
    with out.open('rb') as inp:assert sum(1 for _ in inp)==n[-1]+1
    d.to_csv(dense.dest/(b+'-sources.csv.gz'),index=False,compression={'method':'gzip','compresslevel':1})
    stats.write_text(json.dumps(dict(bands=b,kept=len(d),counts=n.tolist(),fingerprint=h.hexdigest())))
    print('merged',b,n.tolist(),round(time.monotonic()-started,1),'seconds',flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--tile',type=int,default=28)
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--block',type=int,default=6000)
    parser.add_argument('--bands',nargs='+',default=['gri','z'])
    args=parser.parse_args()
    dense.tile=args.tile
    dense.dest=ROOT/('dense' if args.tile==4 else f'dense{args.tile}')
    dense.center=dict(fields())[args.tile][:2]
    q=dense.load()
    print('total',len(q),q.groupby('filter').size().to_dict(),flush=True)
    base=ROOT/f'blocks{args.tile}'
    base.mkdir(exist_ok=True)
    f=compile_range(base/'range.so')
    for b in args.bands:
        if (ROOT/'halt').exists():break
        if not b or not set(b)<=set('griz'):raise ValueError(b)
        compute(q,b,f,base,args.jobs,args.block)


if __name__=='__main__':main()
