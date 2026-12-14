"""Search the MPC isolated file with at least one single-position visit."""
from sky import DATA,rows,stations
from tracks import load
from pivot import Pivot,library
from all_fourth import run as remote
from near_epoch import scan
from quick import measure
from verify_visits import run as verify
from scipy.spatial import cKDTree
import pandas as pd,numpy as np,time,shutil,argparse

def singles(a):
    order=np.lexsort((a['mjd'],a['name'],a['code']))
    v=a[order]
    sep=np.r_[True,(np.diff(v['mjd'])>.5)|(v['code'][1:]!=v['code'][:-1])|
              (v['name'][1:]!=v['name'][:-1]),True]
    only=sep[1:]&sep[:-1]
    usable=(v['mjd']>48000)&(v['mjd']<61500)&(v['mag']>0)&(v['mag']<30)
    usable&=np.isin(v['code'],list(stations()))&~np.isin(v['code'],[b'333',b'C51'])
    print('single-position visits',only.sum(),'usable',sum(only&usable),flush=True)
    return order[only&usable]

def prepare(short):
    a=rows()
    d,ix=load()
    usable=(d.rms<.4)&(d.mag>0)&(d.mag<30)&(d.code!='333')&d.mjd.between(48000,61500)
    usable&=d.code.isin([s.decode() for s in stations()])
    if short:
        b=d[usable].copy()
    else:
        b=d[usable&(d.hours>.12)].copy()
    k=singles(a)
    c=pd.DataFrame.from_records(a[k])
    for col in ['name','code']: c[col]=c[col].str.decode('ascii').str.strip()
    c['n']=1
    c['start']=len(ix)+np.arange(len(c))
    c['err']=np.inf
    c['vx']=c['vy']=c['hours']=0.
    c['rmin'],c['rmax']=28.,400.
    s=pd.concat([b,c],ignore_index=True)
    s['orig']=np.arange(len(s))
    print('multi-visit rows',len(b),'short',sum(b.hours<=.12),'singletons by station',c.code.value_counts().head(15).to_dict(),flush=True)
    return s,np.r_[ix,k]

class Lone(Pivot):
    def search(self,j):
        # Skip middle visits with no geometrically plausible single partner.
        if not self.single[j]:
            self.tree=self.one
            ids=self.pairs(j)
            if not len(ids):return
        self.tree=self.all
        ids=self.pairs(j)
        left=ids[self.t[ids]<self.t[j]]
        right=ids[self.t[ids]>self.t[j]]
        if not len(left) or not len(right):return
        masks=(self.single,self.long,self.short)
        for p in range(3):
            for q in range(3):
                if not (self.single[j] or p==0 or q==0):continue
                if self.include_short!=(self.short[j] or p==2 or q==2):continue
                yield from self.screen(j,left[masks[p][left]],right[masks[q][right]])

class LocalTree:
    def __init__(self,u,mask):
        self.ids=np.flatnonzero(mask)
        self.tree=cKDTree(u[self.ids])
    def query_ball_point(self,u,r):
        return self.ids[self.tree.query_ball_point(u,r)]

def seed(tag,short=False):
    folder=DATA/tag
    folder.mkdir(exist_ok=True)
    s,idx=prepare(short)
    s.to_csv(folder/'selected.csv',index=False)
    np.save(folder/'obsid.npy',idx)
    # Use a finite observer-velocity differencing interval for singletons.
    # Their rate uncertainty is infinite, so they have zero rate weight.
    diff=s.copy()
    diff.loc[diff.n==1,'hours']=.5
    l=Lone(diff,maglim=5.95 if short else 6.6)
    l.include_short=short
    l.single=s.n.values==1
    l.short=(~l.single)&(s.hours.values<=.12)
    l.long=(~l.single)&(~l.short)
    l.all=l.tree
    l.one=LocalTree(l.u,l.single)
    l.fn=library()
    l.trials=0
    l.buffer=np.empty(300000,dtype='i8')
    cols=['i','j','k','epoch','loss','sep','H','x','y','z','vx','vy','vz']
    start=time.monotonic()
    for k in range(0,len(s),250):
        dst=folder/f'batch{k}.csv'
        if dst.exists():continue
        out=[h for j in range(k,min(k+250,len(s))) for h in l.search(j)]
        tmp=dst.with_suffix('.tmp')
        pd.DataFrame(out,columns=cols).to_csv(tmp,index=False)
        tmp.replace(dst)
        print(k,l.trials,l.counts.tolist(),round(time.monotonic()-start,2),flush=True)

def follow(tag):
    for branch in [tag,'near_'+tag]:
        if branch==tag:remote(tag)
        else:
            scan(tag,jobs=3)
            shutil.copyfile(DATA/tag/'obsid.npy',DATA/branch/'obsid.npy')
            shutil.copyfile(DATA/branch/'near.csv',DATA/branch/'cube.csv')
        print('follow',branch,flush=True)
        if len(pd.read_csv(DATA/branch/'cube.csv')):
            measure(branch,16.)
            verify(branch,strict=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--short',action='store_true')
    p.add_argument('--stage',choices=['both','seed','follow'],default='both')
    opt=p.parse_args()
    tag='lone_short' if opt.short else 'lone'
    if opt.stage!='follow':seed(tag,opt.short)
    if opt.stage!='seed':follow(tag)
