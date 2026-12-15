"""Mask known tracks, rescan the residual sky and add synthetic faint sources."""
from tess_blind import *
from tess_site import trajectory


def project(t,w,name):
    u=geocentric(name,t)-trajectory(name)(t)
    return w.all_world2pix(np.column_stack(lonlat(u)),0)


def residual(t,image,w,name):
    t,x,wt,ref=clean(t,image)
    true=project(t,w,name)
    y,x0=np.indices(x.shape[1:])
    gap=np.hypot(x0-true[:,0,None,None],y-true[:,1,None,None])
    before=np.count_nonzero(wt)
    wt[gap<3.5]=0.
    print('masked',before-np.count_nonzero(wt),'of',before,flush=True)
    h,v=smooth(x,wt)
    dt,h,v,n=bins(t,h,v)
    peaks,_=search(dt,h,v,w,1.,trajectory(name))
    print(peaks.groupby('direction').head(3).round(3).to_string(index=False),flush=True)
    return peaks


def injections(t,im,w,name):
    # Separate parallel tracks whose centers remain at least 5 pixels
    # apart. Every flux level starts over from the original image series.
    y,x=np.indices(im.shape[1:])
    xy=project(t,w,name)
    lower,upper=np.min(xy,axis=0),np.max(xy,axis=0)
    shifts=np.array([(dx,dy) for dy in range(-45,46,5) for dx in range(-40,41,5)
        if abs(dy)>=5 and lower[1]+dy>=3 and upper[1]+dy<im.shape[1]-3 and
        lower[0]+dx>=3 and upper[0]+dx<im.shape[2]-3])
    if len(shifts)>24:
        shifts=shifts[np.random.default_rng(382).choice(len(shifts),24,replace=False)]
    print('injections per run',len(shifts),flush=True)
    assert len(shifts)>3
    pattern=np.zeros(im.shape,dtype='f4')
    sig=.76
    for a,b in shifts:
        x0=xy[:,0]+a
        y0=xy[:,1]+b
        px=np.exp(-.5*((x[0]-x0[:,None])/sig)**2)
        py=np.exp(-.5*((y[:,0]-y0[:,None])/sig)**2)
        pattern+=py[:,:,None]*px[:,None,:]/(2*np.pi*sig**2)
    result=[]
    for flux in (0.,.12,.20,.30,.40):
        if paused():raise RuntimeError('paused')
        tt,arr,wt,ref=clean(t,im+flux*pattern)
        dt,h,v,n=bins(tt,*smooth(arr,wt))
        p=project(dt,w,name)
        # Use the same coordinate translations to standardize all trials.
        a,b=np.mgrid[-50:51,-50:51]
        off=np.c_[b.ravel(),a.ravel()]
        inside=(np.min(p[:,0])+off[:,0]>=2)&(np.max(p[:,0])+off[:,0]<h.shape[2]-3)&(np.min(p[:,1])+off[:,1]>=2)&(np.max(p[:,1])+off[:,1]<h.shape[1]-3)
        test=off[inside]
        # Estimate the noise from the unmodified series, keeping it fixed
        # so that injected tracks cannot inflate neighboring controls.
        if flux==0:
            f,den=estimate(h,v,p[:,None,:]+test)
            valid=(np.hypot(*test.T)>3)&(den.sum(axis=0)>.45*np.median(den.sum(axis=0)))
            level=score(f,den)[valid]
            cen=np.median(level)
            spread=1.4826*np.median(abs(level-cen))
        f,den=estimate(h,v,p[:,None,:]+shifts)
        s=(score(f,den)-cen)/spread
        epochs=np.stack([score(f[part],den[part]) for part in np.array_split(np.arange(len(p)),5)])
        pos=(epochs>0).sum(axis=0)
        print('flux',flux,'scores',np.percentile(s,[10,50,90]).round(2),'pass',sum((s>7)&(pos>=4)),len(s),flush=True)
        result.extend(dict(name=name,flux=flux,dx=a,dy=b,score=z,positive=count) for (a,b),z,count in zip(shifts,s,pos))
    return pd.DataFrame(result)


def run(name):
    t,im,w,sha=source(name)
    prefix=name.replace(' ','')
    residual(t,im,w,name).to_csv(base/(prefix+'-other.csv'),index=False)
    injections(t,im,w,name).to_csv(base/(prefix+'-added.csv'),index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('name',choices=list(cases))
    run(p.parse_args().name)
