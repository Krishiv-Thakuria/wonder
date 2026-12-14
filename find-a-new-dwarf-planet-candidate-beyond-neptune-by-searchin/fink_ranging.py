"""Sample orbital uncertainty for Rubin triples before querying isolated rows.

Stage one does not assume the nearest isolated row is moving slowly. Stage
two restores its entire track and looks for new, separate earlier seasons.
"""
from pathlib import Path
import argparse,time,subprocess
import numpy as np,pandas as pd
from sky import DATA,SYSTEM,rows,stations,vec,tdb,observer,AS,norm,dot,elements
from fink_search import ROOT,output
from fink_orbits import obs
from anchors import Arc
from all_fourth import catalog
from fink_follow import pack
from quick import Rapid
from bridge import keys

def sources(first,last):
    for field in range(first,last):
        for r in (4320,2700,1800):
            p=output(field,r)
            f=p/'profiles.csv'
            if not f.exists():continue
            d=pd.read_csv(f)
            if not len(d):continue
            a=pd.read_csv(p/'alerts.csv')
            z=obs(a)
            for s in d.itertuples():
                ids=[s.i,s.j,s.k]
                yield dict(cone=p.name,idx=s.Index,i=s.i,j=s.j,k=s.k,mag=s.V,
                           rough=s.H,ref=s.match,sep=s.distance),z[ids]

def sample(ar,n=2400):
    # Find the envelope over a broad range first. Refine independently
    # at each radial velocity to include narrow curved likelihood regions.
    speed=np.linspace(-1,1,91)
    z=np.geomspace(27,420,920)
    w=speed[:,None]*np.sqrt(2*SYSTEM/z)
    st,c,err=ar.profile(z,w)
    r=norm(st[:,:3])
    v=dot(st[:,3:],st[:,3:])
    c[(v>2.04*SYSTEM/r)|(err>.58)]=np.inf
    cost=c.reshape(w.shape)
    step=np.log(z[1]/z[0])
    ij=np.flatnonzero(np.isfinite(cost.min(axis=1)))
    if not len(ij):return np.empty((0,6))
    sel=cost[ij]<np.inf
    lower=np.maximum(sel.argmax(axis=1)-1,0)
    upper=np.minimum(len(z)-sel[:,::-1].argmax(axis=1),len(z)-1)
    x=np.linspace(0,1,95)
    mag=np.exp(np.log(z[lower,None])+step*(upper-lower)[:,None]*x)
    vel=speed[ij,None]*np.sqrt(2*SYSTEM/mag)
    ss,c,err=ar.profile(mag,vel)
    ok=(dot(ss[:,3:],ss[:,3:])<2*SYSTEM/norm(ss[:,:3]))&(err<.34)
    hits=ss[ok]
    if len(hits)>n:
        hits=hits[np.linspace(0,len(hits)-1,n).astype(int)]
    return hits

def build(dest,first,last):
    table=[]
    raw=[]
    ends=[]
    count=0
    with (dest/'grid.bin').open('wb') as fp:
        for meta,a in sources(first,last):
            ar=Arc(a)
            st=sample(ar)
            if not len(st):continue
            t=np.broadcast_to(np.r_[ar.epoch,a['mjd']],(len(st),4))
            np.column_stack([st,t]).astype('f8').tofile(fp)
            count+=len(st)
            table.append(dict(meta,epoch=ar.epoch,count=len(st),end=count))
            raw.append(a)
            if len(table)%100==0:print('arcs',len(table),'states',count,flush=True)
    pd.DataFrame(table).to_csv(dest/'table.csv',index=False)
    np.save(dest/'arcs.npy',np.array(raw))
    print('total arcs',len(table),'states',count,flush=True)
    return count

def lookup(dest,path,tag,dist,jobs=2):
    exe=(dest/'rarcs').resolve()
    if not exe.exists():
        subprocess.run(['c++','-O3','-std=c++17','all_fourth.cpp','-o',exe],check=True)
    out=dest/(tag+'.csv')
    subprocess.run([exe,catalog(),path,out,str(dist),'both',str(jobs)],check=True)
    with out.open('wb') as fp:
        fp.write(b'seed,row,gap,sep\n')
        for i in range(jobs):
            p=out.with_name(out.name+'.'+str(i))
            fp.write(p.read_bytes())
            p.unlink()
    return pd.read_csv(out)

def coarse(dest):
    s=np.memmap(dest/'grid.bin',mode='r',dtype='f8').reshape(-1,10)
    d=pd.read_csv(dest/'table.csv')
    a=lookup(dest,dest/'grid.bin','matches',24)
    a=a[a.gap>140].copy()
    a['arc']=np.searchsorted(d.end.values,a.seed.values,side='right')
    m=a.sort_values('sep').drop_duplicates(['arc','row'])
    print('hits',len(a),'distinct',len(m),'arcs',m.arc.nunique(),flush=True)
    v=rows()[m.row.to_numpy()]
    keep=(np.isin(v['code'],list(stations())))&((abs(v['mag']-d.mag.values[m.arc.values])<2.1)|(v['mag']<5))
    m=m[keep].copy()
    m[keys]=s[m.seed.to_numpy(),:6]
    m.to_csv(dest/'coarse.csv',index=False)
    print('usable',len(m),flush=True)
    del s
    (dest/'grid.bin').unlink()

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--first',type=int,default=0)
    p.add_argument('--last',type=int,default=33)
    a=p.parse_args()
    dest=ROOT/f'range{a.first}_{a.last}'
    dest.mkdir(exist_ok=True)
    if build(dest,a.first,a.last):
        coarse(dest)
