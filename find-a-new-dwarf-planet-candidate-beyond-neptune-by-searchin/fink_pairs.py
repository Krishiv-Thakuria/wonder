"""Link an alert pair to a single pre-existing isolated MPC visit."""
import argparse,ctypes as ct,subprocess,time
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from sky import DATA,AS,norm,vec,tdb,basis,observer,rows,dtype
from pivot import Pivot,library
from fink_search import coord
from fink_archive import ROOT,cones,json
from lone import prepare

def indexfn():
    so=DATA/'fink_pairs.so'
    subprocess.run(['c++','-O3','-std=c++17','-shared','-fPIC','fink_pairs.cpp','-o',so],check=True)
    fn=ct.CDLL(str(so.resolve())).pair_index
    fn.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_int64]
    fn.restype=ct.c_int64
    return fn

def sample():
    p=ROOT/'older.csv'
    if not p.exists():
        s,idx=prepare(True)
        s.to_csv(p,index=False)
        np.save(ROOT/'obsid.npy',idx)
    d=pd.read_csv(p,dtype={'code':str,'name':str},keep_default_na=False,low_memory=False)
    d.loc[d.n==1,'hours']=.5
    return d

def combined(old,alerts):
    b=pd.DataFrame(dict(ra=alerts.ra,dec=alerts.dec,mjd=alerts.mjd,mag=alerts.V,
                       code='X05',name=alerts.diaSourceId.astype(str),hours=.5,n=1,
                       rms=0,err=np.inf,vx=0.,vy=0.,rmin=27.,rmax=420.))
    return pd.concat([old,b],ignore_index=True)

def run(dest,old,pairfn,coarse):
    info=json.loads((dest/'stats.json').read_text())
    j=info['index']
    begin=time.monotonic()
    output=dest/'archive.csv'
    cols=['i','j','k','epoch','loss','sep','H','x','y','z','vx','vy','vz']
    if info['nights']<2:
        pd.DataFrame(columns=cols).to_csv(output,index=False)
        return
    a=pd.read_csv(dest/'alerts.csv')
    x=coord(a,cones()[j])
    indices=np.empty((2000000,2),dtype='i8')
    n=pairfn(x.ctypes.data,len(x),indices.ctypes.data,len(indices))
    if n<0:raise ValueError('too many pairs')
    print(time.ctime(),dest.name,'pairs',n,flush=True)
    hits=[]
    trials=0
    if n:
        ii=indices[:n]
        # Only older visits can precede the earlier of the two alerts.
        s=combined(old,a)
        q=Pivot(s,maglim=6.75)
        q.fn=coarse
        q.trials=0
        q.tree=cKDTree(q.u[:len(old)])
        q.buffer=np.empty(120000,dtype='i8')
        starts=np.r_[0,1+np.flatnonzero(np.diff(ii[:,0])),n]
        for m,l in zip(starts[:-1],starts[1:]):
            mid=len(old)+ii[m,0]
            left=q.pairs(mid,140)
            left=left[q.t[left]<q.t[mid]]
            right=len(old)+ii[m:l,1]
            for h in q.screen(mid,left,right):
                # Only store local alert row numbers in the result.
                h['j']-=len(old)
                h['k']-=len(old)
                hits.append(h)
        trials=q.trials
    tmp=output.with_suffix('.tmp')
    d=pd.DataFrame(hits,columns=cols)
    d.to_csv(tmp,index=False)
    tmp.replace(output)
    if len(d):
        names=old.name.values[d.i.values]
        if (names=='RL00js0').any():
            print('RL00js0',d[names=='RL00js0'][['i','j','k','H','loss']].round(3).to_string(index=False))
    info.update(pairs=n,tests=trials,seeds=len(hits))
    (dest/'archive.json').write_text(json.dumps(info))
    print(time.ctime(),dest.name,'tests',trials,'seeds',len(hits),
          'seconds',round(time.monotonic()-begin,2),flush=True)

def watch(wait):
    end=time.monotonic()+wait
    old=sample()
    pairfn=indexfn()
    coarse=library()
    failed=set()
    while True:
        for p in sorted(ROOT.glob('cone*/stats.json')):
            dest=p.parent
            if dest in failed or (dest/'archive.csv').exists():continue
            try:run(dest,old,pairfn,coarse)
            except Exception as e:
                print('failure',dest.name,repr(e)[:180],flush=True)
                failed.add(dest)
        if time.monotonic()>=end:break
        time.sleep(40)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--wait',type=int,default=0)
    watch(p.parse_args().wait)
