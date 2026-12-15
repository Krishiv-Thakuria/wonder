"""Conditional recovery test with only one synthetic point in each of five years."""
from four_years import *
from sky import SYSTEM,basis,unit,lonlat,elements,observer,tdb
from orbit import Fit
from ztf_extra import cols

def simulate(times,years,center,N=24):
    rng=np.random.default_rng(401735)
    axis=vec(*center[:2])
    frame=basis(axis)
    o=observer(times,site)
    t=tdb(times)
    mid=np.mean(t)
    f=Fit(times,site,np.zeros(len(t)),np.zeros(len(t)),.1,epoch=mid)
    selected=[]
    tried=0
    for dist in [95.,135.,200.,310.,480.,750.]:
        successes=0
        for _ in range(N*20):
            tried+=1
            angle=rng.uniform(-1.1,1.1)
            w=np.array([np.cos(angle),np.sin(angle),0.])*rng.uniform(.7,1.16)
            w[2]=rng.uniform(-.43,.43)
            vel=w@frame*np.sqrt(SYSTEM/dist)
            p=o.mean(axis=0)+axis*dist+np.r_[rng.uniform(-.12,.12,2),0.]@frame
            state=np.r_[p,vel]
            if elements(state)['q']<22:continue
            # Recenter the trajectory to maximize the number of seasons
            # falling inside this field; do not assume exposure coverage.
            raw=(p+(t-mid)[:,None]*vel-o)@frame.T
            xy=raw[:,:2]/raw[:,2:]
            shift=(xy.min(axis=0)+xy.max(axis=0))/2.
            state[:3]-=dist*(shift@frame[:2])
            u=f.evaluate(state,t,o)[0]
            good=norm(u-axis)*AS<3600*center[2]-25
            years_in=np.unique(years[good])
            if len(years_in)<5:continue
            take=np.sort(rng.choice(years_in,5,replace=False))
            ix=np.array([rng.choice(np.flatnonzero(good&(years==y))) for y in take])
            if np.ptp(times[ix])>2350.:continue
            sig=.105
            v=unit(u[ix]+rng.normal(0.,sig/AS,(5,3)))
            ra,dec=lonlat(v)
            idx=len(selected)
            q=pd.DataFrame(dict(id=[f'plant{idx}-{j}' for j in range(5)],mjd=times[ix],
                year=years[ix],ra=ra,dec=dec,V=21.75+rng.normal(0.,.14,5),sim=idx))
            selected.append((dist,state,q))
            successes+=1
            if successes==N:break
        print('synthetic geometry',dist,successes,'cumulative tried',tried,flush=True)
    return selected

def exercise(records,sample,center,folder):
    f=build(folder)
    lib=predict(folder)
    w=folder/'control'
    w.mkdir(exist_ok=True)
    background=sample[['ra','dec','mjd','V','year','id']].assign(sim=-1)
    # The middle (third) season is excluded from all four-position seeds.
    raw=pd.concat([q for _,_,q in records],ignore_index=True)
    train=raw[raw.index%5!=2]
    d=pd.concat([background,train],ignore_index=True).sort_values(['mjd','ra','id']).reset_index(drop=True)
    held=raw[raw.index%5==2].reset_index(drop=True)
    cnt,z=scan(f,d,center[:2],w/'control.part',83.)
    a=fitall(d,z,center[:2],station=site,minimum=82.)
    def good(x):
        v=d.sim.values[x[keys].to_numpy(int)]
        return np.where(np.ptp(v,axis=1)==0,v[:,0],-1)
    seeds=good(z)
    confirmed=good(a)
    hits,n=match(lib,held,a,center,w,window=2600.,station=site,seeds=d)
    print('seed counts',cnt.tolist(),'to',len(a),'predictions',n.tolist(),flush=True)
    ok=hits[(hits.control==0)&(hits.sep<1.3)&(confirmed[hits.trial.values]==held.sim.values[hits.member.values])]
    passed=confirmed[ok.trial.to_numpy()]
    stats=[]
    for j,(dist,state,q) in enumerate(records):
        r=dict(sim=j,distance=dist,seed=j in seeds,refit=j in confirmed,match=j in passed)
        if j in confirmed:
            row=a.iloc[np.flatnonzero(confirmed==j)[0]]
            sub=q.drop(index=2)
            u=Fit(sub.mjd,site,sub.ra,sub.dec,.105,epoch=row.epoch)
            g=u.solve(row[cols].to_numpy(float))
            pred,cov,_=g.predict(q.mjd.values[2:3],site)
            gap=AS*norm(vec(*pred.T)-vec(q.ra.iloc[2],q.dec.iloc[2]))[0]
            r.update(rms=g.rms,err=gap,sigma=np.sqrt(np.linalg.eigvalsh(cov)[0,-1]))
        stats.append(r)
    result=pd.DataFrame(stats)
    print(result.groupby('distance')[['seed','refit','match']].sum().to_string(),flush=True)
    print('held errors (arcsec)',result.err.describe().round(4).to_dict(),flush=True)
    result.to_csv(folder/'controls.csv',index=False)
    return result

def run(N):
    ex=all_visits().sort_values('mjd').reset_index(drop=True)
    q,center=source('outer',0,ex)
    stamps=q.drop_duplicates('mjd').sort_values('mjd')
    rec=simulate(stamps.mjd.to_numpy(),stamps.year.to_numpy(),center,N)
    sample=select(q,480)
    exercise(rec,sample,center,base/'planted')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=16)
    run(p.parse_args().count)
