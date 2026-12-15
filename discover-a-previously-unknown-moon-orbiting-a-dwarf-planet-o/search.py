"""Per-visit source search on registered calibrated images."""
import numpy as np
from frames import *
from collections import defaultdict
def radial(a,r):
    out=np.zeros_like(a)
    for i in range(int(r.max())+1):
        m=(r>=i)&(r<i+1)
        if m.any():out[m]=np.median(a[m])
    return out
def score(a):
    y,x=np.indices(a.shape)-len(a)//2
    r=np.hypot(x,y)
    # Suppress smooth structure, then normalize against other position angles.
    b=ndi.gaussian_filter(a,.8)-ndi.gaussian_filter(a,2.6)
    b-=radial(b,r)
    sig=1.4826*radial(abs(b),r)
    return b/np.maximum(np.median(sig[r>24])*.85,ndi.gaussian_filter(sig,1.1))
def combine(z):
    # Cap positive outliers relative to the other frames.
    med=np.sort(z,axis=0)[(len(z)-1)//2]
    return np.minimum(z,med+2).mean(axis=0)*np.sqrt(len(z))
def group(targets):
    groups=defaultdict(list)
    for r in sorted(rows(),key=lambda r:r['t_min']):
        if r['target_name'] not in targets or not (cache/(r['obs_id']+'.bin')).exists():continue
        groups[(r['target_name'],r['obs_id'][:6],r['instrument_name'])].append(r)
    return groups
def maps(rs,k=39):
    y,x=np.mgrid[-k:k+1,-k:k+1]
    out=[]
    for r in rs:
        a,cd,(u,v),amp,w,res,exp=locate(r)
        if min(u,v,a.shape[1]-u,a.shape[0]-v)<k+2 or w<.65 or w>3.5:continue
        s=ndi.map_coordinates(a,[y+v,x+u],order=1)
        out.append((r,cd,score(s),s))
    return out
def peaks(z,inner=5,outer=35):
    k=len(z)//2
    y,x=np.indices(z.shape)-k
    r=np.hypot(x,y)
    j,i=np.where((ndi.maximum_filter(z,5)==z)&(r>=inner)&(r<=outer))
    return sorted([(z[v,u],u-k,v-k) for v,u in zip(j,i)],reverse=True)
if __name__=='__main__':
    import sys
    for key,rs in group(sys.argv[1:]).items():
        m=maps(rs)
        if len(m)<2:continue
        z=np.array([v[2] for v in m]);cd=m[0][1]
        print(*key,len(z),round(rs[0]['t_min'],3))
        for val,x,y in peaks(combine(z))[:5]:
            a=z[:,y+39,x+39]
            print('%5.1f (%3d,%3d)'%(val,x,y),np.round(cd@[x,y],3),np.round(a,1))
