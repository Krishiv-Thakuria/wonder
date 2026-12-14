"""Extend triplets to one or more very short-baseline detections.

Require at least one longer, more significant measurement and a measured
brightness for each visit. Two dimensions of sky velocity are not informative
on some of these short nights. Always require independent support.
"""
from sky import DATA,rows,stations
from tracks import load
from triples import Link,select
from fourth import index,find
import time,numpy as np,pandas as pd,argparse

def visits():
    allrows,_=load()
    select1=select(allrows,.5)
    eligible=(allrows.hours<=.12)&(allrows.rms<.4)&(allrows.mag>0)&(allrows.code!='333')
    eligible&=allrows.code.isin([s.decode() for s in stations()])
    short=allrows[eligible].copy().reset_index(names='orig')
    select1['short']=False
    short['short']=True
    return pd.concat([select1,short],ignore_index=True)

class Mixed(Link):
    def search(self,j,dry=False):
        idx=self.pairs(j)
        past=idx[self.t[idx]<self.t[j]]
        future=idx[self.t[idx]>self.t[j]]
        if not len(past) or not len(future):return
        quick=self.quick
        a,b=past[~quick[past]],past[quick[past]]
        c,d=future[~quick[future]],future[quick[future]]
        # Exclude pure long-baseline and pure short-baseline combinations.
        if quick[j]:sets=[(a,c,1),(a,d,2),(b,c,2)]
        else:sets=[(a,d,1),(b,c,1),(b,d,2)]
        for left,right,count in sets:
            self.trials[count-1]+=len(left)*len(right)
            if dry or count>self.maxshort:continue
            yield from self.combine(j,left,right)

def run(args):
    s=visits()
    print('long,short',(~s.short).sum(),s.short.sum(),flush=True)
    link=Mixed(s,shuffle=args.shuffle,maglim=args.maglim)
    link.maxshort=args.maxshort
    link.quick=s.short.values
    link.trials=np.zeros(2,dtype=np.int64)
    start=time.monotonic()
    if args.dry:
        for j in range(len(s)):list(link.search(j,True))
        print(link.trials,time.monotonic()-start,flush=True)
        return
    folder=DATA/args.tag
    folder.mkdir(exist_ok=True)
    s.to_csv(folder/'selected.csv',index=False)
    for k in range(0,len(s),250):
        path=folder/f'batch{k}.csv'
        if path.exists():continue
        hits=[x for j in range(k,min(len(s),k+250)) for x in link.search(j)]
        tmp=path.with_suffix('.tmp')
        pd.DataFrame(hits,columns=['i','j','k','epoch','loss','sep','H','x','y','z','vx','vy','vz']).to_csv(tmp,index=False)
        tmp.replace(path)
        print(k,len(hits),link.counts.tolist(),link.trials.tolist(),round(time.monotonic()-start,2),flush=True)
    obs=rows()
    ids,tree=index(obs)
    find(args.tag,obs,ids,tree)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--dry',action='store_true')
    for key,default in dict(shuffle=0,maglim=6.1,maxshort=1,tag='sparse').items():
        p.add_argument('--'+key,type=type(default),default=default)
    run(p.parse_args())
