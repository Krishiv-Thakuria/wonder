"""Compare unused exposures with both frozen R209 forecasts."""
from decam_predict13 import *
def holds(day,directory=where,verbose=True):
    p='pan-plan.csv' if day==56501 else f'forecast-{day}.csv'
    images0=list(images(directory,[day],verbose,p))
    candidates={}
    for f in images0:
        if not .5<f.ksum<1.5:continue
        # Repeated warp of a given exposure is not new evidence.
        key=round(f.t,6)
        if key not in candidates or f.valid.mean()>candidates[key].valid.mean():candidates[key]=f
    return [candidates[t] for t in sorted(candidates)]
def scores(x,m,verbose=True):
    t=np.array([a.t for a in x])
    mid=t.mean()
    y,c,_=m.predict(np.r_[mid,t],'F51')
    u,v=np.linalg.eigh(c[0])
    axes=v[:,::-1]
    sigma=np.sqrt(u[::-1])
    # Sample the major axis every 0.1 arcsec and a small orthogonal grid.
    step=.1
    lim=int(np.ceil((sigma[0]*3.+.65)/step))
    wid=int(np.ceil((sigma[1]*2.+.30)/step))
    grid=np.stack(np.meshgrid(np.arange(-lim,lim+1),np.arange(-wid,wid+1)),axis=-1).reshape(-1,2)*step
    off=grid@axes.T
    z=[]
    for a,rd in zip(x,y[1:]):
        pos=unproject(off,rd)
        p=a.w.all_world2pix(pos,0)
        z.append(sample(a,p))
    mat=np.column_stack(z)
    m0=norm(off).argmin()
    weights=np.array([np.clip(a.expected,1.,4.) for a in x])
    mask=np.isfinite(mat)
    count=mask.sum(axis=1)
    power=np.nansum(np.clip(mat,-5.,5.)*weights,axis=1)/np.sqrt(np.maximum(1.,mask@(weights*weights)))
    power[count<max(1,.65*len(x))]=np.nan
    if verbose:
        print('epoch',round(mid,6),'sigma',np.round(sigma,3),'center',np.round(mat[m0],3),'stack',round(power[m0],3),flush=True)
    if not np.isfinite(power).any():return
    k=np.nanargmax(power)
    if verbose:print('peak',round(power[k],3),'along across',np.round(grid[k],3),'east north',np.round(off[k],3),'each',np.round(mat[k],3),flush=True)
    return dict(mjd=mid,peak=power[k],center=power[m0],n=count[k],dx=off[k,0],dy=off[k,1],along=grid[k,0],across=grid[k,1],
                major=sigma[0],minor=sigma[1],ra=y[0,0],dec=y[0,1])
def compare(days,directory=where):
    rows=[]
    for day in days:
        print('day',day)
        x=holds(day,directory)
        if not x:continue
        for label in ['short','long']:
            print(label,flush=True)
            z=scores(x,solution(label))
            if z:rows.append(dict(day=day,label=label,**z))
    return pd.DataFrame(rows)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('days',type=int,nargs='+')
    compare(a.parse_args().days)
