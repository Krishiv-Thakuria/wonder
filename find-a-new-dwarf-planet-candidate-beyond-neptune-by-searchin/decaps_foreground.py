"""Assess repeat Pan-STARRS detections around candidate positions with local shifts."""
from decaps_report import *
from sky import basis
from scipy.spatial import cKDTree
w=strip/'groups-11-16800'
scope=w.name
def subset():
    a,b=[pd.read_csv(dest/f'decaps-{k}.csv.gz') for k in ['orbits','positions']]
    a=a[(a.scope==scope)&(a.hold<1.)].sort_values('rms')
    b=b[b.scope==scope].set_index('id')
    ids=list(dict.fromkeys(' '.join(a.ids).split()))
    return a,b.loc[ids]
def freeze():
    a,b=subset()
    x=pd.concat([pd.read_csv(w/'ps1'/f'{k}.csv.gz') for k in b.index],ignore_index=True)
    x=x[['id','objID','detectID','filterID','obsTime','ra','dec','psfFlux','psfFluxErr','psfQfPerfect']]
    x.to_csv(dest/'decaps-ps1.csv.gz',index=False,compression={'method':'gzip','mtime':0})
def check(r,a,shift):
    b=a[(a.psfFlux>0)&(a.psfQfPerfect>.83)].copy()
    b['mag']=-2.5*np.log10(b.psfFlux/3631.)
    b['V']=b.mag+b.filterID.map({1:-.44,2:.31,3:.58,4:.72,5:.76})
    b=b[abs(b.V-r.V)<.85].copy()
    origin=vec(r.ra,r.dec)
    y=AS*(vec(b.ra,b.dec)-origin)@basis(origin)[:2].T
    b['distance']=norm(y)
    candidates=b[b.distance<.42].copy()
    n=np.zeros(len(shift),int)
    for k,g in b.groupby('objID').indices.items():
        g=np.asarray(g)
        t=b.obsTime.values[g]
        if len(g)<3 or np.ptp(t)<300:continue
        center=y[g].mean(axis=0)
        m=norm(shift-center)<.42+max(norm(y[g]-center))
        for j in np.flatnonzero(m):
            keep=norm(y[g]-shift[j])<.42
            if np.unique(t[keep].astype(int)).size>=3 and np.ptp(t[keep])>300:n[j]+=1
    return candidates.sort_values('distance'),n
def run(partial=False):
    a,b=subset()
    rng=np.random.default_rng(47543)
    phi=rng.uniform(0,2*np.pi,4096)
    shift=np.r_[[[0.,0.]],np.sqrt(rng.uniform(1.5**2,6.**2,len(phi)))[:,None]*np.c_[np.cos(phi),np.sin(phi)]]
    z={}
    if not partial:x=pd.read_csv(dest/'decaps-ps1.csv.gz')
    for k,r in b.iterrows():
        if partial:
            if not (w/'ps1'/f'{k}.csv.gz').exists():continue
            g=pd.read_csv(w/'ps1'/f'{k}.csv.gz')
        else:g=x[x.id==k]
        assert len(g)>0
        near,n=check(r,g,shift)
        z[k]=(n>0).astype(int)
        if n[0]:
            print(k,r['filter'],round(r.V,3),'closest',round(near.distance.min(),3),'shifted fraction',round(z[k][1:].mean(),4),flush=True)
            print(near[['objID','obsTime','filterID','distance','mag','V']].round(3).head(8).to_string(index=False))
    print('coverage',len(z),len(b),flush=True)
    for row in a.itertuples():
        ids=row.ids.split()
        if not all(i in z for i in ids):continue
        joint=sum(z[i] for i in ids)
        print('case',row.trial,'repeat sources',joint[0],'shift mean',round(joint[1:].mean(),3),'at least this many',sum(joint[1:]>=joint[0]))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--partial',action='store_true')
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    run(a.partial)
