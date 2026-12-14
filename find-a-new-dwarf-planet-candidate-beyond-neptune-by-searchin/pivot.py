"""Test one long visit plus two very short visits, in any order."""
from sky import SYSTEM,DATA,rows
from sparse import visits
from triples import Link
from fourth import index,find,load_seeds
import ctypes as ct
import numpy as np,pandas as pd
import subprocess,time,argparse

def library():
    binary=DATA/'pivot.so'
    subprocess.run(['c++','-std=c++17','-O3','-fPIC','-shared','pivot.cpp','-o',str(binary)],check=True)
    fn=ct.CDLL(str(binary.resolve())).screen
    arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn.argtypes=[arr,arr,ct.c_int64,ct.c_int64,ct.c_double,ct.c_double,ct.c_double,
                 np.ctypeslib.ndpointer(dtype=np.int64,flags='C_CONTIGUOUS'),ct.c_int64]
    fn.restype=ct.c_int64
    return fn

class Pivot(Link):
    def endpoints(self,j,ids):
        b=self.b[j]
        u=self.u[ids]@b.T
        o=self.o[ids]@b.T
        h=u[:,:2]/u[:,2:]
        A=o[:,:2]-h*o[:,2:]-(self.o[j]@b.T)[:2]
        t=(self.t[ids]-self.t[j])[:,None]
        return np.ascontiguousarray(np.column_stack([h,h/t,A/t,self.m[ids]]))

    def screen(self,j,left,right):
        if not len(left) or not len(right):return
        out=self.buffer
        a=self.endpoints(j,left)
        b=self.endpoints(j,right)
        n=self.fn(a,b,len(a),len(b),self.m[j],self.limit,SYSTEM,out,len(out))
        if n<0:
            if len(a)==1:raise OverflowError('buffer too small')
            k=len(a)//2
            yield from self.screen(j,left[:k],right)
            yield from self.screen(j,left[k:],right)
            return
        self.trials+=len(a)*len(b)
        if not n:return
        i,k=np.divmod(out[:n],len(b))
        yield from self.combine(j,left[i],right[k],paired=True)

    def search(self,j):
        ids=self.pairs(j)
        a=ids[self.t[ids]<self.t[j]]
        b=ids[self.t[ids]>self.t[j]]
        if not len(a) or not len(b):return
        if self.short[j]:
            yield from self.screen(j,a[self.short[a]],b[~self.short[b]])
            yield from self.screen(j,a[~self.short[a]],b[self.short[b]])
        else:yield from self.screen(j,a[self.short[a]],b[self.short[b]])

class Brief(Pivot):
    def search(self,j):
        ids=self.pairs(j)
        yield from self.screen(j,ids[self.t[ids]<self.t[j]],ids[self.t[ids]>self.t[j]])

def run(brief=False):
    f=DATA/('brief' if brief else 'pivot')
    f.mkdir(exist_ok=True)
    d=visits()
    if brief:d=d[d.short].reset_index(drop=True)
    d.to_csv(f/'selected.csv',index=False)
    l=(Brief if brief else Pivot)(d,maglim=5.45)
    l.short=d.short.values
    l.fn=library()
    l.buffer=np.empty(300000,dtype='i8')
    l.trials=0
    start=time.monotonic()
    cols=['i','j','k','epoch','loss','sep','H','x','y','z','vx','vy','vz']
    for k in range(0,len(d),250):
        p=f/f'batch{k}.csv'
        if p.exists():continue
        a=[x for j in range(k,min(len(d),k+250)) for x in l.search(j)]
        tmp=p.with_suffix('.tmp')
        pd.DataFrame(a,columns=cols).to_csv(tmp,index=False)
        tmp.replace(p)
        print(k,len(a),l.trials,l.counts.tolist(),round(time.monotonic()-start,2),flush=True)

def choose():
    a,s=load_seeds('pivot')
    print('seeds',len(a),'trials with two short',s.short.values[a[['i','j','k']].values].sum(axis=1).min())
    print('cuts',a[['H','q','r','inc','loss','years']].describe())
    sample=a.query('q>25 and inc<80 and r>=35').sort_values('loss').head(165000)
    f=DATA/'wide'
    f.mkdir(exist_ok=True)
    s.to_csv(f/'selected.csv',index=False)
    sample.to_csv(f/'batch0.csv',index=False)
    print('selected',len(sample),flush=True)
    obs=rows()
    ids,tree=index(obs)
    find('wide',obs,ids,tree)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--verify',action='store_true')
    p.add_argument('--seeds-only',action='store_true')
    p.add_argument('--brief',action='store_true')
    opts=p.parse_args()
    if opts.verify:
        from additional import verify
        verify()
    else:
        run(opts.brief)
        if not opts.seeds_only and not opts.brief:choose()
