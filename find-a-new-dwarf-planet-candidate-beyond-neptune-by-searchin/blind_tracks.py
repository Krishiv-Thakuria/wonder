"""Search calibrated CFHT peak lists for slow movers without supplying target locations."""
import argparse
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sky import AS,C,tdb,observer,vec,basis,norm,dtype,SYSTEM,drift
from blind_catalog import fields,output_dir,ROOT
from pixels import unproject
from anchors import Arc

def load(key,all_epochs=False):
    ids=fields[key][3]
    if not all_epochs:ids=ids[:6]
    a=[]
    for exp in ids:
        p=output_dir(key,exp)/'peaks.csv'
        d=pd.read_csv(p)
        d['row']=np.arange(len(d))
        a.append(d)
    return a

def coords(d):
    return d[['east','north']].to_numpy()

def screen(a,sn=3.2,dmin=.45,ratio=(.57,1.68)):
    # Veto positions present on a different night. Use all extracted peaks for
    # the veto, including ones not compact enough for a moving-source seed.
    trees=[cKDTree(coords(d)) for d in a]
    ds=[]
    for d in a:
        u=d[(d.sn>=sn)&(d.peak<28000)&(d.err<1.3)&(d.s/d.width).between(*ratio)].copy()
        hits=[tree.query(coords(u),distance_upper_bound=dmin)[0] for tree,v in zip(trees,a)
              if abs(v.mjd.iloc[0]-d.mjd.iloc[0])>.5]
        if hits:u=u[np.isinf(np.min(hits,axis=0))]
        ds.append(u.reset_index(drop=True))
    return ds

def reflex(center,ts):
    # Angular rate at unit distance, including observatory rotation.
    rot=basis(vec(*center))[:2]
    o=observer(np.array(ts),'T14')
    return -(o[-1]-o[0])@rot.T*AS/np.ptp(ts)/24

def plausible(vel,ref,pad=.28):
    # A bound object's intrinsic velocity is bounded by escape speed.
    # Approximate range as r-1 at opposition and allow for projection.
    z=np.geomspace(25,450,160)
    limit=np.sqrt(2*SYSTEM/z)*AS/24/(z-1)+pad
    grid=ref[None,:]/(z-1)[:,None]
    if not len(vel):return np.empty(0,dtype=bool)
    return np.concatenate([(norm(v[:,None]-grid)<limit).any(axis=1)
                           for v in np.array_split(vel,1+len(vel)//2000)])

def tracklets(ds,center):
    t=np.array([d.mjd.iloc[0] for d in ds])
    assert len(t)==3 and np.all(np.diff(t)>0) and np.ptp(t)<.4
    dt=(t-t.mean())*24
    xy=[coords(d) for d in ds]
    trees=[cKDTree(x) for x in xy]
    pairs=trees[0].sparse_distance_matrix(trees[2],8*np.ptp(dt),output_type='ndarray')
    pairs=pairs[pairs['v']>.25*np.ptp(dt)]
    i,j=pairs['i'],pairs['j']
    v=(xy[2][j]-xy[0][i])/np.ptp(dt)
    ok=plausible(v,reflex(center,t),pad=.08+.38/np.ptp(dt))
    i,j,v=i[ok],j[ok],v[ok]
    mid=xy[0][i]+v*(dt[1]-dt[0])
    r,k=trees[1].query(mid)
    use=r<.42
    ind=np.column_stack([i[use],k[use],j[use]])
    positions=np.stack([x[ind[:,n]] for n,x in enumerate(xy)],axis=1)
    def values(col):
        return np.column_stack([d[col].values[ind[:,n]] for n,d in enumerate(ds)])
    mag=values('mag')
    sn=values('sn')
    w=1/(.045**2+(.187*values('err'))**2)
    mat=np.stack([np.ones(3),dt],axis=1)
    inv=np.linalg.inv((mat.T[None]*w[:,None])@mat)
    beta=inv@((mat.T[None]*w[:,None])@positions)
    err=norm(positions-mat@beta)
    loss=(err**2*w).sum(axis=1)
    tab=pd.DataFrame(dict(mjd=t.mean(),east=beta[:,0,0],north=beta[:,0,1],
                          ve=beta[:,1,0],vn=beta[:,1,1],sigv=np.sqrt(inv[:,1,1]),
                          mag=mag.mean(axis=1),dm=np.ptp(mag,axis=1),sn=sn.min(axis=1),chi2=loss,
                          row0=values('row')[:,0],row1=values('row')[:,1],row2=values('row')[:,2]))
    result=tab[(loss<18)&(tab.dm<1.45)].copy().reset_index(drop=True)
    print('pairs',len(pairs),'bound-like',len(i),'middle',len(ind),'coherent',len(result))
    return result

def obs_for(rows):
    a=np.zeros(len(rows),dtype=dtype)
    a['code']=b'T14'
    for col in ['ra','dec','mag','mjd']:
        a[col]=[r[col] for r in rows]
    return a

def trackrows(row,a):
    return [d.iloc[int(row[f'row{j}'])] for j,d in enumerate(a[3*int(row['night']):][:3])]

def link(tracks,a):
    first,second=(tracks[tracks.night==i] for i in range(2))
    if not len(first) or not len(second):return pd.DataFrame()
    xy=coords(second)
    out=[]
    for n,r in first.iterrows():
        dt=24*(second.mjd.values-r.mjd)
        vel=(xy-[r.east,r.north])/dt[:,None]
        ok=norm(vel-[r.ve,r.vn])<.16+4*r.sigv
        ok&=norm(vel-second[['ve','vn']].values)<.16+4*second.sigv.values
        ok&=abs(second.mag.values-r.mag)<1.5
        for m,s in second[ok].iterrows():
            obs=obs_for(trackrows(r,a)+trackrows(s,a))
            ar=Arc(obs)
            result=ar.grid()
            if result is None:continue
            state,c,rms,lo,hi=result
            out.append(dict(i=n,j=m,epoch=ar.epoch,mag=obs['mag'].mean(),rms=rms,chi2=c,
                            low=lo,high=hi,**dict(zip(['x','y','z','vx','vy','vz'],state))))
    return pd.DataFrame(out)

def predict(state,epoch,t,center):
    t=np.atleast_1d(t)
    o=observer(t,'T14')
    dt=tdb(t)-epoch
    x=drift(state,dt)-o
    for _ in range(3):x=drift(state,dt-norm(x)/C)-o
    uv=x@basis(vec(*center)).T
    return AS*uv[:,:2]/uv[:,2:]

def run(key):
    center=fields[key][:2]
    a=load(key)
    d=screen(a)
    print(key,'peaks',list(map(len,a)),'compact transients',list(map(len,d)))
    tabs=[]
    for i in range(2):
        tab=tracklets(d[i*3:i*3+3],center)
        tab['night']=i
        tab['ra'],tab['dec']=unproject(coords(tab),center).T
        tabs.append(tab)
    tracks=pd.concat(tabs,ignore_index=True)
    dest=ROOT/key
    # A bound fit needs a velocity consistent with the measured centroids.
    # A failed profile is only diagnostic because its fitted sky rate is fixed.
    tracks['profile']=[Arc(obs_for(trackrows(row,a))).grid() is not None for _,row in tracks.iterrows()]
    print('admit single-night profile',tracks.profile.sum())
    print(tracks.nlargest(10,'sn').round(4).to_string())
    tracks.to_csv(dest/'trails.csv',index=False)
    pairs=link(tracks,a)
    pairs.to_csv(dest/'links.csv',index=False)
    print('links',len(pairs))
    if len(pairs):print(pairs.nsmallest(8,'rms').round(5).to_string())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',choices=list(fields))
    for key in p.parse_args().fields:run(key)
