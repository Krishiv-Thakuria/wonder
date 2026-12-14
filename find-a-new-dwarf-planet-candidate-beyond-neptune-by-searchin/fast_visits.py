"""A single extra short visit, bounded by two longer measured visits.

Complement ultra.py by including station 705 below 0.06 h and allowing
higher rates elsewhere when measurement errors could explain them.
"""
from tracks import load,tracklets,reflex
from pivot import Pivot,library
from triples import select
from sky import DATA,rows,stations
from scipy.spatial import cKDTree
import pandas as pd,numpy as np,time
from all_fourth import run as scan
from quick import measure
from verify_visits import run as audit

class Single(Pivot):
    def search(self,j):
        # Only long partners can accompany a short middle visit.
        self.tree=self.longtree if self.new[j] else self.fulltree
        ids=self.pairs(j)
        left=ids[self.t[ids]<self.t[j]]
        right=ids[self.t[ids]>self.t[j]]
        if self.new[j]:yield from self.screen(j,left,right)
        else:
            yield from self.screen(j,left[self.new[left]],right[~self.new[right]])
            yield from self.screen(j,left[~self.new[left]],right[self.new[right]])

def run():
    tag='seconds'
    f=DATA/tag
    f.mkdir(exist_ok=True)
    df,ix=load()
    b=select(df,.5)
    x,j=tracklets(rows(),extra=True)
    tiny=pd.concat([reflex(x.iloc[k:k+5000]) for k in range(0,len(x),5000)],ignore_index=True)
    tiny=tiny.query("rms<.4 and code!='333' and mag>0").copy()
    tiny=tiny[tiny.code.isin([x.decode() for x in stations()])].copy()
    tiny['start']+=len(ix)
    s=pd.concat([b,tiny],ignore_index=True)
    s['orig']=np.arange(len(s))
    s.to_csv(f/'selected.csv',index=False)
    np.save(f/'obsid.npy',np.r_[ix,j])
    print('long',len(b),'short',len(tiny),'705',sum(tiny.code=='705'),flush=True)
    l=Single(s,maglim=5.8)
    l.new=np.arange(len(s))>=len(b)
    l.fulltree=l.tree
    l.longtree=cKDTree(l.u[:len(b)])
    l.trials=0
    l.buffer=np.empty(300000,dtype='i8')
    l.fn=library()
    start=time.monotonic()
    cols=['i','j','k','epoch','loss','sep','H','x','y','z','vx','vy','vz']
    for k in range(0,len(s),250):
        p=f/f'batch{k}.csv'
        if p.exists():continue
        a=[hit for j in range(k,min(len(s),k+250)) for hit in l.search(j)]
        tmp=p.with_suffix('.tmp')
        pd.DataFrame(a,columns=cols).to_csv(tmp,index=False)
        tmp.replace(p)
        print(k,len(a),l.trials,l.counts.tolist(),round(time.monotonic()-start,2),flush=True)
    scan(tag)
    measure(tag,16.)
    audit(tag)
if __name__=='__main__':run()
