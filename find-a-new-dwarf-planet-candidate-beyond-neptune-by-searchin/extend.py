"""Search all modern ITF rows for independent support of a two-season fit."""
import json,time
import numpy as np,pandas as pd
from sky import DATA,AS,rows,norm,vec,daily_earth,unit
from bridge import keys
from fourth import index,path
from tracks import load

def extend():
    frames,ix=load()
    obs=rows()
    df=pd.read_csv(DATA/'bridge.csv',dtype={'first':str,'second':str},keep_default_na=False)
    df=df.sort_values('rms').reset_index(names='seed')
    ids,tree=index(obs)
    print('indexed',len(ids),time.ctime(),flush=True)
    states=df[keys].values
    epochs=df.epoch.values
    other=frames.mjd.values[df.track.values]
    ts=np.arange(48008.,61516.,16.)
    earth=daily_earth()
    ops=earth(ts)
    outfile=DATA/'extended.csv'
    with outfile.open('w') as fp:
        fp.write('seed,row,mjd,gap,sep,code,name,mag\n')
        total=0
        for k in range(0,len(df),32):
            y=states[k:k+32]
            ep=epochs[k:k+32]
            pred=path(y[:,None,:],ep[:,None],ts[None,:],ops)
            coords=np.column_stack([pred.reshape(-1,3),np.tile((ts-55000)*.0006,len(y))])
            idxs=tree.query_ball_point(coords,.0095)
            lens=np.fromiter(map(len,idxs),int,len(idxs))
            if not lens.sum():continue
            seed=np.repeat(np.arange(k,k+len(y)),lens.reshape(len(y),-1).sum(axis=1))
            loc=ids[np.fromiter((i for item in idxs for i in item),int,lens.sum())]
            mid=obs['mjd'][loc]
            gap=np.minimum(abs(mid-epochs[seed]),abs(mid-other[seed]))
            use=gap>140
            seed,loc,gap=seed[use],loc[use],gap[use]
            if not len(seed):continue
            j=obs[loc]
            t=j['mjd']+.0008
            d=norm(path(states[seed],epochs[seed],t,earth(t))-vec(j['ra'],j['dec']))*AS
            select=np.flatnonzero(d<30)
            used=set()
            for m in select:
                key=seed[m],loc[m]
                if key in used:continue
                used.add(key)
                r=j[m]
                fp.write('%d,%d,%.8f,%.4f,%.4f,%s,%s,%g\n'%(df.seed[seed[m]],loc[m],r['mjd'],gap[m],d[m],r['code'].decode(),r['name'].decode().strip().replace(',','_'),r['mag']))
            total+=len(used)
            if k%640==0:
                print('searched',k,'rows',total,time.ctime(),flush=True)
                fp.flush()
    e=pd.read_csv(outfile)
    for r in [1,5,10,30]:
        a=e[e.sep<r]
        print('radius',r,'rows',len(a),'seeds',a.seed.nunique(),'two or more',sum(a.groupby('seed').size()>1))
if __name__=='__main__':extend()
