"""Challenge a distant association by finding competing short-period orbits."""
from rubin_singlefine import *
from rubin_single92 import check
from season_fifth import initial,negative
from orbit import Fit
from collections import defaultdict

def solve(y,state=None,epoch=None):
    f=Fit(y.utc,"X05",y.ra,y.dec,np.hypot(y.sig,.05),limits=(61328.,61403.),epoch=epoch)
    return f.solve(f.initial(2.45) if state is None else state)

def around(d,v,t):
    # Up to three minutes apart. Keep 1.4 arcsec groups of repeated flashes.
    pp=cKDTree(v).query_pairs(1.4/AS,output_type='ndarray')
    i,j=pp.T
    a=abs(t[i]-t[j])<.0021
    ii,jj=pp[a].T
    mat=coo_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(d),len(d)))
    n,ids=connected_components(mat,directed=False)
    blocks=[k for k in np.split(np.argsort(ids),np.cumsum(np.bincount(ids))[:-1])]
    indices=np.array([b[len(b)//2] for b in blocks])
    return indices,blocks,ids

def trial_indices(d,v,t,groups,i):
    k,b,id=groups
    dt=(t-t[i])*24.
    x,y=basis(v[i])[:2]@v.T*AS
    with np.errstate(invalid='ignore',divide='ignore'):
        vx,vy=x/dt,y/dt
    dm=abs(d.V.to_numpy()-d.V.iat[i])
    use=(abs(dt)>15.)&(abs(dt)<7.5*24)&(dm<.83)&(vx<-6)&(vx>-65)&(abs(vy)<42)
    js=k[use[k]]
    # Reject gross inconsistencies in the faster body's predicted intra-night motion.
    z=b[id[i]]
    shift=np.hypot(x[z]-vx[js,None]*dt[z],y[z]-vy[js,None]*dt[z])
    js=js[np.max(shift,axis=1)<.62]
    for j in js[np.argsort(abs(dt[js]))]:
        z=b[id[j]]
        shift=np.hypot(x[z]-vx[j]*dt[z],y[z]-vy[j]*dt[z])
        if np.max(shift)>.59:continue
        if len(b[id[i]])+len(z)<3:continue
        vx0,vy0=vx[j],vy[j]
        # Look for a third night consistent with modest apparent acceleration.
        day=dt/24.
        acc=np.hypot(x-dt*vx0,y-dt*vy0)
        window=4.+(abs(day*(day-day[j]))*11.)+abs(day/day[j])*14.
        take=(acc<window)&(dm<.92)&(abs(day)>.65)&(abs(day-day[j])>.65)&(abs(day)<11.6)
        cand=k[take[k]]
        for k0 in cand:
            other=b[id[k0]]
            if len(other)+len(z)+len(b[id[i]])<5:continue
            yield j,k0

def screen(d,i,geom,groups):
    v,t,o=geom
    reps,blocks,ix=groups
    pairs=list(trial_indices(d,v,t,groups,i))
    if not pairs:return []
    r,w=np.meshgrid(np.linspace(1.62,4.25,19),np.linspace(-.009,.009,15))
    grid=pd.DataFrame(dict(g=1./r.ravel(),w=w.ravel()/r.ravel()))
    ans=[]
    seen=set()
    for start in range(0,len(pairs),36):
        y=np.array(pairs[start:start+36])
        c=np.repeat(np.c_[np.full(len(y),i),y[:,1],y[:,0]],len(grid),axis=0)
        s,epoch=initial(pd.concat([grid]*len(y)),c,(d.ra.iat[i],d.dec.iat[i]),v,o,t)
        ok=negative(s)
        if not ok.any():continue
        idx=np.where(ok)[0]
        mid=c[idx,1]
        sky=predict(s[ok],(t[mid]-epoch[ok])[:,None],o[mid,None,:])[0][:,0]
        gap=AS*norm(sky-v[mid])
        q=np.full(len(c),np.inf)
        q[idx]=gap
        q=q.reshape(len(y),len(grid))
        for row,(j,k) in enumerate(y):
            m=q[row].argmin()
            score=q[row,m]
            if score>8.:continue
            pos=m+row*len(grid)
            ids=tuple(sorted(np.r_[blocks[ix[i]],blocks[ix[j]],blocks[ix[k]]]))
            if ids in seen:continue
            seen.add(ids)
            ans.append((score,ids,s[pos],epoch[pos]))
    return sorted(ans,key=lambda a:a[0])

def grow(d,ans,seed):
    for score,ids,s,t in ans[:28]:
        if stop():return
        part=d.iloc[list(ids)]
        try:
            f=solve(part,s,t)
            if f.rms>.22 or not negative(f.state[None])[0]:continue
            for radius in [1.65,.74,.47,.4]:
                gap=check(f,d)
                keep=d[gap<radius]
                if len(keep)<len(part):break
                if set(keep.measurement_id)==set(part.measurement_id):continue
                part=keep
                f=solve(part,f.state,f.epoch)
            el=elements(f.state)
            if not 1.1<el["r"]<6 or el["e"]>.67 or f.rms>.19 or len(part)<6:continue
            more=part[part.measurement_id!=seed]
            if len(more)==len(part):continue
            alt=solve(more,f.state,f.epoch)
            miss=check(alt,part[part.measurement_id==seed])[0]
            if miss>.43 or not negative(alt.state[None])[0]:continue
            print("found",seed,len(part),part.utc.astype(int).nunique(),round(el["r"],3),round(el["e"],3),
                  round(f.rms,3),round(miss,3),flush=True)
            return part
        except (RuntimeError,ValueError,ArithmeticError,np.linalg.LinAlgError):continue

def search():
    a=prepare()
    d=pd.read_csv(home/"xmm.csv.gz")
    q=pd.read_csv(folder/"results.csv")
    indices=list(dict.fromkeys(int(k) for r in q.itertuples() if r.start>61300. and r.H<6.24 for k in r.idx.split()))
    times,ix=np.unique(d.utc.to_numpy(),return_inverse=True)
    v=vec(d.ra,d.dec);t=tdb(times)[ix];o=observer(times,"X05")[ix]
    groups=around(d,v,t)
    out=folder/"fg"
    out.mkdir(exist_ok=True)
    done=set()
    for p in out.glob("*.csv"):done.update(pd.read_csv(p).measurement_id)
    for k in indices:
        if stop():return
        seed=a.measurement_id.iat[k]
        if seed in done:continue
        row=np.where(d.measurement_id.to_numpy()==seed)[0]
        if len(row)!=1:continue
        i=row[0]
        ans=screen(d,i,(v,t,o),groups)
        print("trials",k,len(ans),time.ctime(),flush=True)
        result=grow(d,ans,seed)
        if result is not None:
            result.to_csv(out/f"{k}.csv",index=False)
            done.update(result.measurement_id)
if __name__=="__main__":search()
