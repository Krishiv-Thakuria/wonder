"""Require every three-epoch subset to pass the kinematic screen."""
import numpy as np,pandas as pd
from itertools import combinations
from collections import defaultdict
from fink_search import output
from fink_orbits import obs,project
from anchors import Arc
from sky import vec,norm,AS,observer,tdb
from known import Catalog
from scipy.spatial import cKDTree

def run():
    p=output(1,1800)
    a=pd.read_csv(p/'alerts.csv')
    d=pd.read_csv(p/'triples.csv')
    triples=set(d[['i','j','k']].itertuples(index=False,name=None))
    ends=defaultdict(list)
    for i,j,k in triples:ends[i,k].append(j)
    sets=[]
    for (i,k),mid in ends.items():
        for j,h in combinations(sorted(mid),2):
            if (i,j,h) in triples and (j,h,k) in triples:sets.append((i,j,h,k))
    print('triples',len(triples),'quartets',len(sets),flush=True)
    entries=obs(a)
    times,index=np.unique(a.mjd.values,return_inverse=True)
    site=observer(times,'X05')
    u=vec(a.ra.values,a.dec.values)
    tree=cKDTree(u)
    t=a.mjd.to_numpy()
    cat=Catalog()
    hits=[]
    for ids in sorted(sets):
        ii=np.array(ids)
        ar=Arc(entries[ii])
        opt=ar.grid(nr=440,nv=17)
        if opt is None:continue
        st,loss,rms,low,high=opt
        if rms>.21:continue
        v=np.median(a.V.values[ii])
        r=norm(st[:3])
        H=v-10*np.log10(r)
        if H>8.0:continue
        pred=project(st,ar.epoch,times,site)
        extra=[]
        for j,ls in enumerate(tree.query_ball_point(pred,1.25/AS)):
            for k in ls:
                if k in ids or index[k]!=j or abs(a.V.iat[k]-v)>1.35:continue
                extra.append(k)
        total=np.array(sorted(ids+tuple(extra)))
        sep,name=min((norm(w-u[ii[1]])*AS,cat.name[j]) for j,w in
                  enumerate(cat.approx(float(tdb(t[ii[1]])),site[index[ii[1]]])))
        hits.append(dict(ids=','.join(map(str,total)),n=len(total),nights=1+sum(np.diff(t[total])>.43),
                   rms=rms,r=r,H=H,low=low,high=high,span=np.ptp(t[total]),near=name,dist=sep))
    q=pd.DataFrame(hits)
    print('passing',len(q),flush=True)
    if len(q):
        q=q.sort_values(['nights','n','rms'],ascending=[False,False,True]).drop_duplicates('ids')
        q.to_csv(p/'quads.csv',index=False)
        print(q.head(20).round(3).to_string(index=False))
if __name__=='__main__':run()
