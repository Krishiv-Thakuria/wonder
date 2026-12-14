"""Compare the streaming and original quartet outputs for manageable windows."""
import tempfile,subprocess,ctypes as ct
from pathlib import Path
import pandas as pd,numpy as np
from ztf_tracks import build,match,coords,keys,root
from ztf_fit import sample


def check():
    d=pd.read_csv(sample,dtype={'id':str})
    d['V']=d.magpsf+d.fid.map({1:-.43,2:.32,3:.55})
    center=(26.4,-1.25)
    root.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        p=Path(tmp)
        fn=build(p)
        lib=p/'original.so'
        subprocess.run(['c++','-std=c++17','-O3','-fPIC','-shared','survey_quad.cpp','-o',lib],check=True)
        old=ct.CDLL(str(lib)).quad
        old.argtypes=fn.argtypes
        old.restype=ct.c_int
        total=0
        for k,b in d.groupby('group'):
            sel=b.iloc[np.linspace(0,len(b)-1,min(24,len(b)),dtype=int)]
            a,q,cnt=match(fn,sel,center,55,p)
            y=np.ascontiguousarray(coords(a,center),dtype='f8')
            z=p/'orig.csv'
            n=np.zeros(5,dtype='i8')
            assert old(y.ctypes.data,len(y),str(z).encode(),n.ctypes.data,55.)==0
            ref=pd.read_csv(z)
            assert np.array_equal(n,cnt) and len(ref)==cnt[-1]
            idx=ref[keys].values
            votes=np.bincount(idx.ravel(),minlength=len(y))
            assert np.array_equal(q.member.values,np.flatnonzero(votes))
            assert np.array_equal(q.support,votes[q.member])
            membership=[{j} for j in range(len(y))]
            for ids in idx:
                group=set.union(*(membership[i] for i in ids))
                for j in group:membership[j]=group
            assert all(r.group==min(membership[r.member]) for r in q.itertuples())
            patterns=set(map(tuple,idx))
            assert all(tuple(row) in patterns for row in q[keys].values)
            total+=len(ref)
        print('identical counts, support and membership across',d.group.nunique(),'windows and',total,'quartets')


if __name__=='__main__':check()
