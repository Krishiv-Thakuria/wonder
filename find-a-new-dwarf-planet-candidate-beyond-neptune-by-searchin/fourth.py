"""Seek a further, unfit night for each three-season seed in the full ITF."""
import argparse, time
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
from sky import DATA,SYSTEM,AS,C,vec,norm,unit,rows,daily_earth,tdb,dot,EQ2ECL,stations
from triples import fg

def load_seeds(tag):
    path=DATA/tag
    s=pd.read_csv(path/'selected.csv',dtype={'code':str,'name':str},keep_default_na=False)
    a=pd.concat([x for x in map(pd.read_csv,sorted(path.glob('batch*.csv'))) if len(x)],ignore_index=True)
    v=a[['vx','vy','vz']].values
    x=a[['x','y','z']].values
    h=np.cross(x,v)
    e=norm(np.cross(v,h)/SYSTEM-unit(x))
    a['q']=dot(h,h)/(SYSTEM*(1+e))
    a['inc']=np.rad2deg(np.arccos((h@EQ2ECL[2])/norm(h)))
    a['years']=(s.mjd.values[a.k]-s.mjd.values[a.i])/365.25
    a['r']=norm(x)
    a['seed']=np.arange(len(a))
    return a,s

def show(a,s):
    d=a.copy()
    for t in ['i','j','k']: d[t]=s.name.values[d[t]]
    print(d[['seed','i','j','k','loss','H','q','inc','r','years']].round(3).to_string(index=False))

def path(state,epoch,t,earth):
    r,v=state[...,:3],state[...,3:]
    dt=t-epoch-norm(r)/C
    f,g,_,_=fg(dt,r,v)
    d=r*f[...,None]+v*g[...,None]-earth
    return unit(d)

def index(obs):
    use=(obs['mjd']>=48000)&(obs['mjd']<61500)
    ids=np.flatnonzero(use)
    coords=np.empty((len(ids),4))
    for i in range(0,len(ids),400000):
        a=obs[ids[i:i+400000]]
        coords[i:i+len(a),:3]=vec(a['ra'],a['dec'])
        coords[i:i+len(a),3]=(a['mjd']-55000)*.0006
    return ids,cKDTree(coords,leafsize=32)

def find(tag,obs,ids,tree):
    a,s=load_seeds(tag)
    print(tag,len(a),'plausible perihelia/inclinations',len(a.query('q>25 and inc<60')),flush=True)
    show(a.query('q>25 and inc<60').nsmallest(5,'loss'),s)
    states=a[['x','y','z','vx','vy','vz']].values
    epochs=a.epoch.values
    nights=s.mjd.values[a[['i','j','k']].values]
    grid=np.arange(48008.,61516.,16.)
    earth=daily_earth()
    ops=earth(grid)
    start=time.monotonic()
    allhits=[]
    for k in range(0,len(a),64):
        y=states[k:k+64]
        ep=epochs[k:k+64]
        directions=path(y[:,None,:],ep[:,None],grid[None,:],ops)
        coords=np.column_stack([directions.reshape(-1,3),np.tile((grid-55000)*.0006,len(y))])
        # Radius covers eight days of 28 au reflex plus the time coordinate.
        idxs=tree.query_ball_point(coords,.0095)
        lens=np.fromiter(map(len,idxs),int,len(idxs))
        if not lens.sum(): continue
        seed=np.repeat(np.arange(k,k+len(y)),lens.reshape(len(y),-1).sum(axis=1))
        ix=ids[np.fromiter((i for row in idxs for i in row),int,lens.sum())]
        mid=obs['mjd'][ix]
        gap=np.min(abs(nights[seed]-mid[:,None]),axis=1)
        use=gap>.55
        seed,ix,gap=seed[use],ix[use],gap[use]
        M=obs[ix]
        t=M['mjd']+.0008
        pos=path(states[seed],epochs[seed],t,earth(t))
        dist=norm(pos-vec(M['ra'],M['dec']))*AS
        ok=dist<5.
        if ok.any():
            allhits.append(np.column_stack([seed[ok],ix[ok],gap[ok],dist[ok]]))
        if k%640==0: print(tag,k,round(time.monotonic()-start,2),flush=True)
    if not allhits:
        print('No extra observations');return
    hit=pd.DataFrame(np.concatenate(allhits),columns=['seed','row','gap','sep']).astype({'seed':int,'row':int})
    hit=hit.drop_duplicates(['seed','row'])
    h=obs[hit.row.values]
    hit['mjd']=h['mjd']
    hit['name']=np.char.strip(h['name']).astype(str)
    hit['code']=h['code'].astype(str)
    hit['mag']=h['mag']
    hit=hit.sort_values(['seed','mjd'])
    hit.to_csv(DATA/tag/'extra.csv',index=False)
    for gap in [.55,30,140]:
        z=hit[hit.gap>gap]
        print(tag,'min day gap',gap,'seeds',z.seed.nunique(),'rows',len(z),'within 1 arcsec',z[z.sep<1].seed.nunique())
    print(hit[hit.gap>30].nsmallest(10,'sep').round(4).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tags',nargs='+')
    args=p.parse_args()
    obs=rows()
    ids,tree=index(obs)
    print('indexed',len(ids),flush=True)
    for tag in args.tags: find(tag,obs,ids,tree)
