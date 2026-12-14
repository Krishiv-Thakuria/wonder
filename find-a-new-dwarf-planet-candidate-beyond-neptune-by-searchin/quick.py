"""Screen every fourth-night match. Check the fast solutions against DOP853."""
import numpy as np,pandas as pd
import ctypes as ct,subprocess,time,csv,argparse
from sky import DATA,rows,basis,vec,observer,tdb,norm,stations,elements
from orbit import Gravity,gm
from tracks import load
from bridge import keys

class Rapid:
    def __init__(self,dt=16.,tag='quick'):
        target=(DATA/('quick-'+tag+'.so')).resolve()
        subprocess.run(['c++','-std=c++17','-O3','-fPIC','-shared','quick.cpp','-o',target],check=True)
        p=np.ctypeslib.ndpointer(dtype='f8',flags='C_CONTIGUOUS')
        self.fn=ct.CDLL(str(target)).evaluate
        self.fn.argtypes=[p,p,ct.c_double,ct.c_int,p,ct.c_double,p,ct.c_int,ct.c_double,p]
        self.fn.restype=ct.c_int
        g=Gravity(33000,63000)
        self.poly=np.ascontiguousarray(np.moveaxis(g.ephem.c,0,-1))
        self.start=g.ephem.x[0]
        self.dt=dt

    def evaluate(self,state,epoch,obs):
        out=np.empty((len(obs),2,7))
        rc=self.fn(self.poly,gm,self.start,len(self.poly),state,epoch,obs,len(obs),self.dt,out)
        if rc:raise ValueError('numerical range')
        return out

    def fit(self,y,epoch,obs,n,weight):
        for step in range(7):
            mat=self.evaluate(y,epoch,obs)
            a=(mat[:n]*weight[:n,None,None]).reshape(-1,7)
            delta=np.linalg.lstsq(a[:,1:],-a[:,0],rcond=None)[0]
            if norm(delta[:3])>20 or norm(delta[3:])>.02:raise ValueError('divergent correction')
            y=y+delta
            if norm(delta[:3])<1.e-8 and norm(delta[3:])<1.e-11:break
        mat=self.evaluate(y,epoch,obs)
        err=norm(mat[:,:,0])
        return y,err

def subset(tag):
    d=DATA/tag
    e=pd.read_csv(d/'cube.csv')
    use=np.sort(e.seed.unique())
    frames=[]
    start=0
    for file in sorted(d.glob('batch*.csv')):
        chunk=pd.read_csv(file)
        i,j=np.searchsorted(use,[start,start+len(chunk)])
        if j>i:
            m=chunk.iloc[use[i:j]-start].copy()
            m.index=use[i:j]
            frames.append(m)
        start+=len(chunk)
    a=pd.concat(frames)
    s=pd.read_csv(d/'selected.csv',dtype={'code':str,'name':str},keep_default_na=False)
    return e,a,s

def measure(tag,dt):
    fast=Rapid(dt,tag)
    e,a,s=subset(tag)
    folder=DATA/tag
    original=rows()
    ix=np.load((folder if (folder/'obsid.npy').exists() else DATA)/'obsid.npy')
    # Cache the native row number for every training position.
    start=s.start.to_numpy()
    n=s.n.to_numpy()
    labels=s.name.to_numpy()
    visits=a[['i','j','k']].values.astype(int)
    groups=e.groupby('seed').row.agg(list)
    states=np.ascontiguousarray(a[keys].to_numpy(dtype=float))
    used=np.unique(visits)
    inputs={i:ix[start[i]:start[i]+n[i]] for i in used}
    rownum=np.unique(np.r_[np.concatenate(list(inputs.values())),e.row.values])
    r=original[rownum]
    ok=np.isin(r['code'],list(stations()))
    v=vec(r['ra'],r['dec'])
    obs=np.column_stack([tdb(r['mjd']),observer(r['mjd'],r['code']),v,basis(v)[:,:2].reshape(-1,6)])
    assert obs.shape==(len(r),13)
    weights=1/np.where(np.isin(r['code'],[b'X05',b'F52',b'W84',b'F51',b'T09',b'568']),.16,.28)
    output=folder/'rapid.csv'
    started=time.monotonic()
    with output.open('w') as fp:
        writer=csv.writer(fp)
        writer.writerow(['seed','n','n_test','training','held','nearest','joint','worst','a','q','inc','r','labels'])
        for k,(seed,t) in enumerate(zip(a.index,a.epoch.values)):
            trip=visits[k]
            train=np.concatenate([inputs[i] for i in trip])
            test=np.asarray(groups.at[seed])
            idx=np.searchsorted(rownum,np.r_[train,test])
            if not ok[idx].all(): continue
            count=len(train)
            block=obs[idx]
            w=weights[idx]
            try:
                y,err=fast.fit(states[k],t,block,count,w)
                rms=lambda x: np.sqrt(np.mean(x*x))
                training=rms(err[:count])
                held=rms(err[count:])
                best=err[count:].min()
                joint=worst=np.nan
                if training<.7 and held<50:
                    y,post=fast.fit(y,t,block,len(block),w)
                    joint=rms(post)
                    worst=post.max()
                el=elements(y)
                writer.writerow([seed,count,len(test),training,held,best,joint,worst,el['a'],el['q'],el['inc'],el['r'],' '.join(labels[trip])])
            except (ValueError,np.linalg.LinAlgError):continue
            if k%250==0:fp.flush();print(k,len(a),round(time.monotonic()-started,2),flush=True)
    d=pd.read_csv(output)
    print('nominal matches',len(a),'screened',len(d),'joint',d.joint.count())
    print('training <.3 and nearest <.5',len(d.query('training<.30 and nearest<.5')))
    good=d.query('joint<.30 and a>0 and r>28')
    print('low joint',len(good),'held <.5',len(good[good.held<.5]))
    print(good.nsmallest(12,'held').round(4).to_string(index=False))
    old=folder/'validation.csv'
    if old.exists():
        compare=d.merge(pd.read_csv(old),on='seed',suffixes=('','_adaptive'))
        for key in ['training','held','joint']:
            print(key,'abs difference vs adaptive',abs(compare[key]-compare[key+'_adaptive']).describe().to_dict())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',choices=['sparse','pivot','wide','brief'])
    p.add_argument('--dt',type=float,default=16.)
    args=p.parse_args()
    if args.dt<1:raise ValueError('step too small')
    measure(args.tag,args.dt)
