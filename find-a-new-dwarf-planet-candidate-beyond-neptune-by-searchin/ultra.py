"""Include shorter cadences and nights with nearly stationary motion.

The longer original visits are used as anchors but every triplet must have
at least one previously omitted visit. Save a separate native-row index.
"""
from tracks import load,tracklets,reflex
from pivot import Pivot,library
from triples import select
from sky import DATA,rows,stations
import pandas as pd,numpy as np,time
from all_fourth import run as scan
from quick import measure
from verify_visits import run as audit

def prepare(folder):
    allrows,ix=load()
    base=select(allrows,.5)
    slow=allrows.query("hours>.12 and signif<=.5 and rms<.4 and code!='333' and mag>0").copy()
    x,j=tracklets(rows(),ultra=True)
    tiny=reflex(x)
    tiny=tiny.query("rms<.4 and code!='333' and mag>0").copy()
    for s,name in [(base,'long'),(slow,'slow'),(tiny,'short')]:s['origin']=name
    tiny['start']+=len(ix)
    s=pd.concat([base,slow,tiny],ignore_index=True)
    s=s[s.code.isin([x.decode() for x in stations()])].reset_index(drop=True)
    s['orig']=np.arange(len(s))
    s.to_csv(folder/'selected.csv',index=False)
    np.save(folder/'obsid.npy',np.r_[ix,j])
    print('counts',s.origin.value_counts().to_dict(),flush=True)
    return s

class NewVisits(Pivot):
    def search(self,j):
        ids=self.pairs(j)
        left=ids[self.t[ids]<self.t[j]]
        right=ids[self.t[ids]>self.t[j]]
        if self.new[j]:
            yield from self.screen(j,left,right)
        else:
            yield from self.screen(j,left[self.new[left]],right)
            yield from self.screen(j,left[~self.new[left]],right[self.new[right]])

def run():
    f=DATA/'ultra'
    f.mkdir(exist_ok=True)
    s=prepare(f)
    l=NewVisits(s,maglim=6.1)
    l.new=s.origin.to_numpy()!='long'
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
    scan('ultra')
    measure('ultra',16.)
    audit('ultra')
if __name__=='__main__':run()
