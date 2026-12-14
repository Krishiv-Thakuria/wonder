"""Search for three-season paths, needing two good nights only in the middle."""
import argparse,ctypes as ct,json,time,subprocess
import pandas as pd,numpy as np
from survey_match import prepare,coordinates
from survey_api import ROOT,write
from galactic_fields import fields,exposures,base
from season_fifth import initial,refine,predict,negative
from sky import AS,norm,vec,observer,tdb,elements,basis
from scipy.spatial import cKDTree
from orbit import Fit

dest=base/'bridge'
keys=['i','j','k','l']


def build(folder=dest):
    folder.mkdir(exist_ok=True,parents=True)
    exe=folder/'middle.so'
    subprocess.run(['c++','-std=c++17','-fPIC','-shared','-O3','middle_pair.cpp','-o',str(exe)],check=True)
    f=ct.CDLL(str(exe.resolve())).bridge
    f.argtypes=[ct.c_void_p,ct.c_int,ct.c_char_p,ct.c_void_p,ct.c_double]
    f.restype=ct.c_int
    return f


def select(q):
    return q[(q['flags']==0)&(q.bsemi>.65*q.asemi)&(q.fwhm/q.seeing).between(.68,1.42)&
             (q.err<.13)&(q.V<22.5)].copy()


def seeds(f,d,center,path):
    p=coordinates(d,center)
    order=np.lexsort((p[:,1],p[:,0]))
    d=d.iloc[order].reset_index(drop=True)
    p=np.ascontiguousarray(p[order])
    count=np.zeros(8,dtype='i8')
    code=f(p.ctypes.data,len(p),str(path).encode(),count.ctypes.data,1950.)
    if code:raise RuntimeError((code,count))
    s=pd.read_csv(path)
    path.unlink()
    return d,s,count


def orbit(d,s,center):
    ids=s[keys].values.astype(int)
    v=vec(d.ra,d.dec)
    t,ix=np.unique(d.mjd.to_numpy(),return_inverse=True)
    obs=observer(t,'W84')[ix]
    t=tdb(t)[ix]
    init,epoch=initial(s,ids,center,v,obs,t)
    best,loss=refine(init,t[ids]-epoch[:,None],obs[ids],v[ids])
    return best,epoch,loss


def extra(q,d,s,best,epoch,use,folder,key):
    # Verify with time and direction in one index. Include the full
    # shape and magnitude range of the wide sample for the fifth night.
    times,ix=np.unique(q.mjd.values,return_inverse=True)
    obs=observer(times,'W84')
    t=tdb(times)
    u=vec(q.ra,q.dec)
    tree=cKDTree(np.column_stack([u*AS,ix*8.]))
    trials=[]
    tested=0
    for block in range(0,len(use),128):
        j=use[block:block+128]
        v=predict(best[j],t[None,:]-epoch[j,None],obs[None,:,:])[0]
        points=np.concatenate([v*AS,np.broadcast_to(np.arange(len(t))*8.,v.shape[:2])[:,:,None]],axis=2)
        matches=tree.query_ball_point(points,2.5,return_sorted=False)
        for k,r in enumerate(j):
            positions=d.iloc[s.loc[r,keys].values.astype(int)]
            ok=np.min(abs(times[:,None]-positions.mjd.values),axis=1)>.5
            tested+=int(sum(ok))
            mv=positions.V.median()
            for a in np.flatnonzero(ok):
                for l in matches[k,a]:
                    if abs(q.V.iloc[l]-mv)>1.35:continue
                    z=pd.concat([positions,q.iloc[[l]]],ignore_index=True)
                    rec=dict(seed=r,id=q.id.iloc[l],dist=norm(v[k,a]-u[l])*AS,ids=' '.join(z.id),passed=False)
                    try:
                        f=Fit(z.mjd.values,'W84',z.ra.values,z.dec.values,.2,epoch=epoch[r]).solve(best[r])
                        e=elements(f.state)
                        H=np.median(z.V.values-5*np.log10(e['r']*norm(f.state[:3]-f.obs)))
                        rec.update(H=H,rms=f.rms,maximum=norm(f.res).max(),**e)
                        if e['a']>0 and f.rms<.25:
                            rec.update(passed=True)
                            name=key+'-'+str(r)+'-'+str(l)
                            np.savez(folder/(name+'.npz'),state=f.state,epoch=f.epoch,cov=f.cov)
                            z.to_csv(folder/(name+'.csv'),index=False)
                    except (ValueError,np.linalg.LinAlgError) as exc:
                        rec['error']=type(exc).__name__
                    trials.append(rec)
    if trials:pd.DataFrame(trials).to_csv(folder/(key+'-fifth.csv'),index=False)
    return tested,len(trials),sum(x['passed'] for x in trials)


def search(f,key,q,d,center,folder=dest,offset=51544.):
    started=time.monotonic()
    d,s,count=seeds(f,d,center,folder/(key+'.tmp'))
    stats=dict(field=key,wide=len(q),selected=len(d),nights=d.mjd.astype(int).nunique(),
               counts=count.tolist(),seasons=0,refined=0,tested=0,extras=0,passed=0)
    print('matched',key,len(q),len(d),count.tolist(),round(time.monotonic()-started,2),flush=True)
    if len(s):
        years=np.floor((d.mjd.to_numpy()[s[keys].values]-offset)/365.25).astype(int)
        valid=(years[:,0]<years[:,1])&(years[:,1]==years[:,2])&(years[:,2]<years[:,3])
        s=s[valid].reset_index(drop=True)
        stats.update(seasons=len(s))
    if len(s):
        fits=[orbit(d,s.iloc[k:k+2000],center) for k in range(0,len(s),2000)]
        best,epoch,loss=[np.concatenate(z) for z in zip(*fits)]
        s['rms2']=loss
        s['r']=norm(best[:,:3])
        s['Hrough']=np.median(d.V.values[s[keys].values],axis=1)-10*np.log10(s.r)
        use=np.flatnonzero((loss<.30)&(s.r>50))
        tested,extras,passing=extra(q,d,s,best,epoch,use,folder,key)
        stats.update(refined=len(use),tested=tested,extras=extras,passed=passing)
        d.to_csv(folder/(key+'-sources.csv.gz'),index=False)
        s.to_csv(folder/(key+'-paths.csv.gz'),index=False)
    tmp=folder/(key+'.tmp')
    tmp.write_text(json.dumps(stats))
    tmp.replace(tmp.with_suffix('.json'))
    print('finished',key,stats['refined'],stats['tested'],stats['extras'],stats['passed'],
          round(time.monotonic()-started,2),flush=True)


def run(a):
    f=build()
    exp=exposures().sort_values('mjd').reset_index(drop=True)
    w=fields()
    end=time.monotonic()+a.minutes*60
    failed=set()
    while True:
        for r in w[(w.tile>=a.start)&(w.tile<a.stop)].itertuples():
            key=f'{r.tile:03d}'
            p=base/(key+'.csv.gz')
            if not p.exists() or (dest/(key+'.json')).exists() or key in failed:continue
            if (ROOT/'halt').exists():return
            q=prepare(pd.read_csv(p),exp,wide=True)
            d=select(q)
            if len(d)>26000:
                print('over limit',key,len(d),flush=True)
                failed.add(key)
                continue
            try:search(f,key,q,d,(r.ra,r.dec))
            except RuntimeError as e:
                print('skipped',key,repr(e)[:150],flush=True)
                failed.add(key)
        if time.monotonic()>=end or (ROOT/'halt').exists():break
        time.sleep(35)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--minutes',type=float,default=0)
    cli.add_argument('--start',type=int,default=0)
    cli.add_argument('--stop',type=int,default=64)
    run(cli.parse_args())
