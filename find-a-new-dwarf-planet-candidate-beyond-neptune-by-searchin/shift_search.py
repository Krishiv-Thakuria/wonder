"""Search the image cube, then reverse all apparent motions as a null trial."""
import numpy as np,pandas as pd
import time,ctypes as ct,subprocess,argparse
from sky import DATA,observer,basis,vec,AS,norm,unit
from pixels import unproject
from shift_map import path,STEP,BAD,layout,fields,output_dir
from field_download import ROOT

def build():
    exe=(DATA/'shift_pairs.so').resolve()
    subprocess.run(['c++','-O3','-std=c++17','-fPIC','-shared','shift_pairs.cpp','-o',str(exe)],check=True)
    fn=ct.CDLL(str(exe)).search
    fn.argtypes=[ct.c_int]+4*[ct.c_void_p]+3*[ct.c_double]+[ct.c_int,ct.c_char_p]
    fn.restype=ct.c_int
    return fn

def coords(key):
    center=fields[key][:2]
    epochs=fields[key][3]
    t=np.asarray([pd.read_csv(output_dir(key,e)/'peaks.csv',nrows=1).mjd[0] for e in epochs])
    w=-observer(t,'T14')@basis(vec(*center))[:2].T*AS
    return t,w

def positions(d,t,w,half,sign=1):
    a,b=d.a.to_numpy(int),d.b.to_numpy(int)
    p=(d[['ax','ay']].values-half)*STEP
    q=(d[['bx','by']].values-half)*STEP
    u=(t[None,:]-t[a,None])/(t[b]-t[a])[:,None]
    dw=w[None]-w[a,None]-u[:,:,None]*(w[b]-w[a])[:,None]
    return p[:,None]+u[:,:,None]*(q-p)[:,None]+dw*sign/d.rho.values[:,None,None]

def reduce(d,xy,sep=.85):
    # Keep highest ranking representative of correlated seed pairs.
    from scipy.spatial import cKDTree
    points=xy[:,[0,5]].reshape(len(d),4)
    tree=cKDTree(points)
    used=np.zeros(len(d),dtype=bool)
    keep=[]
    for i in d.total.to_numpy().argsort()[::-1]:
        if used[i]:continue
        keep.append(i)
        group=np.asarray(tree.query_ball_point(points[i],sep,p=np.inf),int)
        group=group[(norm((points[group]-points[i]).reshape(-1,2,2))<sep).all(axis=1)]
        used[group]=True
    return np.array(keep,dtype=int)

def run(key,fn,threshold=3.5,need=9.,sign=1,maps=None,label=''):
    start=time.monotonic()
    ids=fields[key][3]
    if maps is None:maps=[np.load(path(key,e),mmap_mode='r') for e in ids[:6]]
    n=2*layout(key)
    assert all(m.shape==(n,n) and m.dtype==np.int16 and m.flags.c_contiguous for m in maps)
    pointers=np.array([m.ctypes.data for m in maps],dtype=np.uintp)
    t,w=coords(key)
    hours=(t-t[0])*24
    x,y=w.T.copy()
    base=ROOT/key/('shift'+label+('' if sign>0 else '-null'))
    if fn(n,pointers.ctypes.data,hours.ctypes.data,x.ctypes.data,y.ctypes.data,STEP,threshold,need,sign,
          str(base.with_suffix('.csv')).encode()):raise IOError(str(base))
    d=pd.read_csv(base.with_suffix('.csv'))
    xy=positions(d,t,w,n//2,sign)
    k=reduce(d,xy)
    df=d.iloc[k].copy()
    df['ra'],df['dec']=unproject(xy[k,0],fields[key][:2]).T
    df['ve'],df['vn']=((xy[k,5]-xy[k,0])/hours[5]).T
    df.to_csv(base.with_suffix('.ranked.csv'),index=False)
    print(key,sign,'distinct',len(df),'time',round(time.monotonic()-start,2),flush=True)
    if len(df):print(df.head(8).round(3).to_string(index=False),flush=True)
    return df,xy[k]

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('fields',nargs='+',choices=list(fields))
    a.add_argument('--threshold',type=float,default=3.5)
    a.add_argument('--need',type=float,default=9.)
    args=a.parse_args()
    fn=build()
    for key in args.fields:
        for sign in [1,-1]:run(key,fn,args.threshold,args.need,sign)
