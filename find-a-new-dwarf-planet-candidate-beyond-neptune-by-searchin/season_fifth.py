"""Fit four points by two-body propagation, then require a fifth position.

Use barycentric elliptic drift only as a screen. Refine every promising
case with the full solar-system integrator before interpreting an orbit.
"""
import time,argparse,json
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from sky import vec,observer,basis,AS,SYSTEM,C,norm,unit,tdb,drift,dot
from survey_api import ROOT
from survey_download import fields
from survey_fields import exposures
from orbit import Fit

seeds=ROOT/'seasons'
outdir=ROOT/'fifth'


def initial(x,j,center,dirs,obs,t):
    # Reconstruct Cartesian state from fractional depth and radial rate.
    frame=basis(vec(*center))
    end=j[:,[0,-1]]
    o=obs[end]@frame.T
    u=dirs[end]@frame.T
    tau=t[end]
    dt=tau[:,1]-tau[:,0]
    z=1/x.g.values
    w=x.w.values
    k=SYSTEM*dt**2/z**3
    f=1-.5*k*(1-w*dt)
    g=dt*(1-k/6+k*w*dt*.25)
    Z=np.column_stack([z,z*(f+w*g)])
    rho=(Z-o[:,:,2])/u[:,:,2]
    pos=(o+u*rho[:,:,None])@frame
    te=tau-rho/C
    g=g*(te[:,1]-te[:,0])/dt
    velocity=(pos[:,1]-f[:,None]*pos[:,0])/g[:,None]
    return np.column_stack([pos[:,0],velocity]),te[:,0]


def predict(s,delta,o):
    lag=delta-norm(s[:,:3])[:,None]/C
    for _ in range(3):
        r=drift(s[:,None,:],lag)-o
        lag=delta-norm(r)/C
    return unit(r),norm(r),lag


def negative(s):
    return dot(s[:,3:],s[:,3:])*norm(s[:,:3])<2*SYSTEM


def refine(s,dt,obs,truth):
    # Vectorized small corrections with an approximate state derivative.
    # Reintegrate after each correction. Retain the best bound iterate.
    ncoord=2*truth.shape[1]
    frame=basis(truth)[:,:,:2,:]
    good=negative(s)
    best=s.copy()
    loss=np.full(len(s),np.inf)
    for _ in range(5):
        ids=np.flatnonzero(good)
        if not len(ids):break
        u,r,T=predict(s[ids],dt[ids],obs[ids])
        residual=AS*np.einsum('ntij,ntj->nti',frame[ids],u-truth[ids])
        rms=np.sqrt(np.mean(np.sum(residual**2,axis=2),axis=1))
        improve=rms<loss[ids]
        loss[ids[improve]]=rms[improve]
        best[ids[improve]]=s[ids[improve]]
        J=AS*frame[ids]/r[:,:,None,None]
        design=np.concatenate([J,J*(T/365.25)[:,:,None,None]],axis=3).reshape(-1,ncoord,6)
        d=np.linalg.pinv(design,rcond=1.e-9)@(-residual.reshape(-1,ncoord,1))
        dx=d[:,:,0]
        dx[:,3:]/=365.25
        trial=s[ids]+dx
        for _ in range(6):
            bad=~negative(trial)
            if not np.any(bad):break
            dx[bad]*=.5
            trial[bad]=s[ids[bad]]+dx[bad]
        good[ids]&=negative(trial)
        s[ids]=trial
    return best,loss


def pool(tile,exp):
    # Return to the raw singleton list, allowing the previously flagged or
    # low quality rows to count as leads for an additional observation.
    a=pd.read_csv(ROOT/'fields'/f'{tile:04d}.csv.gz')
    times=exp.mjd.to_numpy()
    t=a.mjd.values
    k=np.searchsorted(times,t)
    lo,hi=np.maximum(0,k-1),np.minimum(k,len(times)-1)
    ix=np.where(abs(times[lo]-t)<abs(times[hi]-t),lo,hi)
    e=exp.iloc[ix].reset_index(drop=True)
    keep=(abs(e.mjd.values-t)<.000005)&(norm(vec(a.ra,a.dec)-vec(e.ra,e.dec))*AS<1.25*3600)
    a['V']=a.mag+e['filter'].map({'g':-.43,'i':.54,'r':.30,'z':.68,'VR':.1})
    a['mjd']=e.mjd+e.exptime/172800.
    a['expnum']=e.expnum
    return a[keep].reset_index(drop=True)


def check(tile,center,exp):
    key=f'{tile:04d}'
    controls=outdir/(key+'.json')
    x=pd.read_csv(seeds/(key+'.csv.gz'))
    stats=dict(tile=tile,possible=len(x),selected=0,tested=0,extras=0,solutions=0)
    if not len(x):
        controls.write_text(json.dumps(stats))
        return
    start=time.time()
    d=pd.read_csv(seeds/(key+'.sources.csv.bz2'))
    ids=x[['i','j','k','l']].to_numpy()
    dirs=vec(d.ra,d.dec)
    times,ind=np.unique(d.mjd.to_numpy(),return_inverse=True)
    t=tdb(times)[ind]
    obs=observer(times,'W84')[ind]
    init,epoch=initial(x,ids,center,dirs,obs,t)
    best,loss=refine(init,t[ids]-epoch[:,None],obs[ids],dirs[ids])
    good=(loss<.30)&(norm(best[:,:3])>50)
    stats['selected']=int(sum(good))
    x['rms2']=loss
    x['dist2']=norm(best[:,:3])
    x.to_csv(outdir/(key+'-screen.csv.gz'),index=False)
    rows=pool(tile,exp)
    vecs=vec(rows.ra,rows.dec)
    tree=cKDTree(vecs)
    times,ix=np.unique(rows.mjd.to_numpy(),return_inverse=True)
    o=observer(times,'W84')
    t=tdb(times)
    output=[]
    chosen=np.flatnonzero(good)
    print('screen',tile,len(chosen),'/',len(x),'epochs',len(t),flush=True)
    mv=np.median(d.V.values[ids],axis=1)
    for step in range(0,len(chosen),96):
        group=chosen[step:step+96]
        u,_,_=predict(best[group],t[None,:]-epoch[group,None],o[None,:,:])
        matches=tree.query_ball_point(u,2.5/AS,return_sorted=False)
        for k,q in enumerate(group):
            dates=d.mjd.values[ids[q]]
            independent=np.min(abs(times[:,None]-dates),axis=1)>.50
            stats['tested']+=int(sum(independent))
            for h in np.flatnonzero(independent):
                for j in matches[k,h]:
                    if ix[j]!=h or abs(rows.V.iloc[j]-mv[q])>1.35:continue
                    dist=AS*norm(u[k,h]-vecs[j])
                    z=pd.concat([d.iloc[ids[q]],rows.iloc[[j]]],ignore_index=True)
                    rec=dict(tile=tile,seed=q,extra=j,id=rows.id.iloc[j],delta=dist,
                             extraMag=rows.V.iloc[j],flag=rows['flags'].iloc[j],rms2=loss[q])
                    try:
                        f=Fit(z.mjd.values,'W84',z.ra.values,z.dec.values,.2,epoch=epoch[q])
                        f.solve(best[q])
                        r=norm(f.state[:3])
                        rec.update(r=r,rms=f.rms,maximum=norm(f.res).max(),bound=bool(negative(f.state[None])[0]),
                            H=np.median(z.V.values-5*np.log10(r*norm(f.state[:3]-f.obs))))
                        if rec['bound'] and rec['rms']<.25:
                            stats['solutions']+=1
                            np.savez(outdir/f'{key}-{q}-{j}.npz',state=f.state,cov=f.cov,epoch=f.epoch)
                            z.to_csv(outdir/f'{key}-{q}-{j}.csv',index=False)
                    except Exception as ex:rec.update(error=type(ex).__name__)
                    output.append(rec)
    stats['extras']=len(output)
    if output:pd.DataFrame(output).to_csv(outdir/(key+'-extra.csv'),index=False)
    controls.write_text(json.dumps(stats))
    print('done',stats,'sec',round(time.time()-start,2),flush=True)


def run(minutes):
    exp=exposures().sort_values('mjd').reset_index(drop=True)
    outdir.mkdir(exist_ok=True)
    end=time.time()+minutes*60
    skip=set()
    while True:
        for tile,field in fields():
            if not (seeds/f'{tile:04d}.json').exists() or tile in skip:continue
            if (outdir/f'{tile:04d}.json').exists():continue
            try:check(tile,field[:2],exp)
            except Exception as e:
                print('failed',tile,repr(e)[:240],flush=True)
                skip.add(tile)
        if time.time()>end or (ROOT/'halt').exists():break
        time.sleep(45)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--minutes',type=float,default=0)
    run(cli.parse_args().minutes)
