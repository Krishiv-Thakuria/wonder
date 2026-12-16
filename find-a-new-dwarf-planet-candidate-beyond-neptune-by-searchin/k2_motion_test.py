"""Estimate sensitivity to the predicted June 7 motion in the confused DECam field."""
from k2_dipole import *
from orbit import Gravity

def predicted_mag():
    from k2_na6 import solution
    from sky import observer,tdb
    fit=solution()
    fit.g=Gravity(57543.,61240.)
    times=np.array([forecast(547329).utc,61234.248148])
    o=observer(times,['W84','X05'])
    u,_,rho=fit.evaluate(fit.state,tdb(times),o)
    r=norm(o+rho[:,None]*u)
    # Scale the July 13 g-band point with both distances, ignoring phase and rotation.
    return 22.88+5*np.log10((r*rho)[0]/(r*rho)[1])

def plants(f,offsets,mag):
    pattern={}
    rate=(f[-1].loc-f[0].loc)/((forecast(f[-1].n).utc-forecast(f[0].n).utc)*86400.)
    for a in f:
        sigma=np.median(list(a.sigmas.values()))
        flux=10.**(.4*(a.magzero-mag))
        im=np.zeros_like(a.im)
        for x,y in offsets+a.loc:
            py,px=np.mgrid[-10:11,-10:11]
            j,i=py+round(y),px+round(x)
            def profile(v):
                return .5*(erf((v+.5)/(np.sqrt(2.)*sigma))-erf((v-.5)/(np.sqrt(2.)*sigma)))
            for t in np.linspace(-.4,.4,5)*a.exptime:
                im[j,i]+=flux*.2*profile(i-x-rate[0]*t)*profile(j-y-rate[1]*t)
        pattern[a.n]=im
    return pattern

def light(f,off):
    values=[]
    for a in f:
        ok=a.mask
        background=np.percentile(a.im[ok],20.)
        vals=at(gaussian_filter(a.im,1.),*(off+a.loc).T)
        values.append(vals-background)
    return np.max(values,axis=0)
def run_test(numbers,save=False,prepared=None):
    if prepared is None:f,axis,center=frames(numbers)
    else:
        f=prepared
        assert [k.n for k in f]==list(numbers)
    y,x=np.mgrid[-119:120,-119:120]
    off=np.c_[x.ravel(),y.ravel()]
    z,count=calculate(f,off,save=save)
    value=light(f,off)
    r=forecast(547329)
    cov=np.array([[r.xx,r.xy],[r.xy,r.yy]])/scale**2
    dist=np.sqrt(np.sum((off@np.linalg.inv(cov))*off,axis=1))
    result=pd.DataFrame(dict(dx=off[:,0],dy=off[:,1],score=z,n=count,sigma=dist,light=value))
    near=dist<3.
    valid=np.isfinite(z)
    clean=valid&(value<350.)
    print('uncertainty ellipse',near.sum(),'in footprint',(valid&near).sum(),
          'after bright cut',(clean&near).sum(),flush=True)
    peak=maximum_filter(np.nan_to_num(z.reshape(x.shape),nan=-1e6),size=7).ravel()==z
    print(result[near&peak].nlargest(8,'score').round(2).to_string(index=False),flush=True)
    for keep in [valid,clean]:
        print('areas with score > 5 inside/outside',int(sum(keep&near&(z>5))),int(sum(keep&~near&(z>5))),
             'best',result[near&peak&keep].nlargest(1,'score').round(2).to_string(index=False),flush=True)
    rate=predicted_mag()
    print('adopted g',round(rate,3),flush=True)
    loc=np.mgrid[-4:5,-4:5].reshape(2,-1).T*26
    index=(loc[:,0]+119)+239*(loc[:,1]+119)
    assert (off[index]==loc).all()
    out=result.iloc[index].copy()
    for key,mag in [('fainter',rate+.5),('predicted',rate),('brighter',rate-.5)]:
        after,_=calculate(f,off,plants=plants(f,loc,mag))
        out[key]=after[index]
        print(key,'at center',out.loc[out.sigma<.1,['score',key]].round(2).to_numpy().tolist(),flush=True)
        for desc,k in [('all',valid[index]),('faint background',clean[index])]:
            subset=out[k&out[key].notna()]
            print(desc,len(subset),'median gain',round((subset[key]-subset.score).median(),2),
                'above 5 before/after',int(sum(subset.score>5)),int(sum(subset[key]>5)),flush=True)
    if save:
        out.to_csv(earthdir/('injections-'+str(len(numbers))+'.csv'),index=False)
        result.to_csv(earthdir/('lookup-'+str(len(numbers))+'.csv.gz'),index=False)
    return out
if __name__=='__main__':run_test([int(n) for n in sys.argv[1:] if n.isdigit()],'--save' in sys.argv)
