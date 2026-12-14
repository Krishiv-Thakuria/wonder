"""Inject moving point sources in memory before filtering, with calibration frozen."""
import argparse,time
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from sky import AS,tdb,observer,vec,basis,norm,SYSTEM,unit,drift,C,EQ2ECL
from field_download import ROOT,fields
from shift_map import layout,STEP,BAD,input_path,output_dir,fits,pixel,wcs,add,path
from shift_search import coords,build,run,positions
from shift_check import sample,run as check

def draw(key,size,seed):
    t,w=coords(key)
    rng=np.random.default_rng(seed)
    half=layout(key)
    edge=half*STEP
    rot=basis(vec(*fields[key][:2]))
    o=observer(t,'T14')
    utc=tdb(t)
    # Bound, circular prograde orbits, random direction within 50 degrees
    # of the projected ecliptic tangent. Draw conditional on both endpoints
    # falling inside the square, without reference to gaps or foreground stars.
    table=[]
    tracks=[]
    for distance in [40,65,100,160,260]:
        n=size*6
        p=rng.uniform(-edge,edge,size=(n*5,2))
        x=unit(np.column_stack([p/AS,np.ones(len(p))])@rot)*distance+o[0]
        a=rng.uniform(-50,50,size=len(x))*np.pi/180
        e=unit(np.cross(EQ2ECL[2],x))
        v=(e*np.cos(a[:,None])+unit(np.cross(x,e))*np.sin(a[:,None]))*np.sqrt(SYSTEM/norm(x))[:,None]
        st=np.column_stack([x,v])
        dt=utc[None]-utc[0]+distance/C
        tau=dt-distance/C
        for _ in range(3):
            d=drift(st[:,None],tau)-o[None]
            tau=dt-norm(d)/C
        sky=d@rot.T
        xy=sky[:,:,:2]/sky[:,:,2:]*AS
        ii=np.flatnonzero(np.max(abs(xy),axis=(1,2))<edge)[:n]
        if len(ii)<n:raise ValueError('too little footprint')
        tracks.append(xy[ii])
        for j,i in enumerate(ii):
            table.append(dict(distance=distance,mag=[22.5,23.5,24.,24.5,25.,25.5][j%6],
                              angle=a[i]*180/np.pi,east=xy[i,0,0],north=xy[i,0,1]))
    return pd.DataFrame(table),np.concatenate(tracks)

def plant(h,meta,fit,center,xy,mag):
    p=pixel(wcs(h),center,fit,xy)
    ny,nx=h.shape
    inside=(p[:,0]>12)&(p[:,0]<nx-13)&(p[:,1]>12)&(p[:,1]<ny-13)
    if not inside.any():return 0
    s=meta.width
    # Use the Gaussian flux convention of blind_catalog on this chip.
    height=10**(.4*(meta.zp-mag[inside]))/(2*np.pi*s*s)
    y,x=np.mgrid[-11:12,-11:12]
    for (u,v),peak in zip(p[inside],height):
        i,j=int(round(u)),int(round(v))
        signal=peak*np.exp(-((x+i-u)**2+(y+j-v)**2)/(2*s*s))
        h.data[j-11:j+12,i-11:i+12]=h.data[j-11:j+12,i-11:i+12].astype(float)+signal
    return int(inside.sum())

def render(key,xy,truth):
    maps=[]
    epoch=fields[key][3]
    center=fields[key][:2]
    half=layout(key)
    for j,exp in enumerate(epoch):
        dest=output_dir(key,exp)
        meta=pd.read_csv(dest/'chips.csv')
        m=np.full((2*half,2*half),BAD,np.int16)
        planted=0
        with fits.open(input_path(key,exp),memmap=False) as hd:
            for r in meta.itertuples():
                fit=np.load(dest/(r.ccd+'.npy'))
                h=hd[r.ccd]
                # Work in floating point on a copy. Do not update any FITS file.
                h.data=h.data.astype(np.float32)
                planted+=plant(h,r,fit,center,xy[:,j],truth.mag.to_numpy())
                add(m,h,r,fit,center)
        print(time.ctime(),key,exp,'planted',planted,flush=True)
        maps.append(m)
    return maps

def matches(pred,xy,tol=.60):
    if not len(pred):return np.zeros(len(xy),bool)
    p=pred[:,[0,5]].reshape(len(pred),4)
    q=xy[:,[0,5]].reshape(len(xy),4)
    tree=cKDTree(p)
    d,i=tree.query(q)
    return (norm((p[i]-q).reshape(-1,2,2))<tol).all(axis=1)

def assess(key,truth,xy,ranked,kept,label):
    t,w=coords(key)
    # Endpoints alone decide association. Check-night support is evaluated
    # separately so that missing pixels are counted in unconditional efficiency.
    truth['seed']=matches(ranked,xy)
    truth['compact']=matches(positions(kept,t,w,layout(key)),xy)
    cols=[c for c in kept.columns if c.startswith('test')]
    if cols:
        need=min(2,len(cols))
        k=kept[(kept[cols]>2).sum(axis=1)>=need]
        truth['checked']=matches(positions(k,t,w,layout(key)),xy)
    else:truth['checked']=False
    original=[np.load(path(key,e),mmap_mode='r') for e in fields[key][3]]
    f=np.column_stack([sample(m,xy[:,i]) for i,m in enumerate(original)])
    truth['clean']=((np.isfinite(f)&(np.abs(f)<2.5))[:,:6]).all(axis=1)
    truth.to_csv(ROOT/key/('recovery'+label+'.csv'),index=False)
    print('total',len(truth),'seed',truth.seed.sum(),'compact',truth.compact.sum(),
          'checked',truth.checked.sum(),flush=True)
    for a in [truth,truth[truth.clean]]:
        print('subset',len(a),flush=True)
        for by in ['mag','distance']:
            print(a.groupby(by)[['seed','compact','checked']].sum().assign(n=a.groupby(by).size()),flush=True)

def experiment(key,fn,size,seed):
    truth,xy=draw(key,size,seed)
    maps=render(key,xy,truth)
    label='-fake'+str(seed)
    df,ranked=run(key,fn,maps=maps,label=label)
    kept=check(key,1,maps,label=label)
    assess(key,truth,xy,ranked,kept,label)
    from shift_motion import diagnostic
    d=diagnostic(key,kept,1,maps)
    n=min(2,len(fields[key][3])-6)
    ok=d[d.moves&(d.checks>=n)]
    t,w=coords(key)
    truth['strict']=matches(positions(ok,t,w,layout(key)),xy)
    truth.to_csv(ROOT/key/('recovery'+label+'.csv'),index=False)
    print('gain plus shape',len(ok),'recovered',truth.strict.sum(),flush=True)
    print(truth.groupby('mag').strict.sum().to_dict(),flush=True)
    print(truth.groupby('distance').strict.sum().to_dict(),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',choices=list(fields))
    p.add_argument('--size',type=int,default=40)
    p.add_argument('--seed',type=int,default=178)
    a=p.parse_args()
    fn=build()
    for key in a.fields:experiment(key,fn,a.size,a.seed)
