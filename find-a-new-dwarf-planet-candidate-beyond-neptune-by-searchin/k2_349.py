"""Evaluate the fixed dense trial 349 across disjoint time groups, with a flux test."""
from k2_c9a_test import *
from k2_additional import window,additional
from k2_na6test import paths_for
target=archive95/'t349'
def packets(group):
    if group=='L':return visits()
    if group in 'EFGH':return paths_for(group)
    if group in 'KM':
        indices=window()[:30] if group=='K' else window()[30:]
        return [additional/f'{k}.npz' for k in indices]
    return names(group)
def nominal():
    d=models()
    return d[d.trial==349].copy()
def block(group):
    # Keep the same tile origins used for the initial and reserved searches.
    if group in 'IJ':rect=np.s_[532:788,140:524]
    elif group in 'GH':rect=np.s_[532:916,268:652]
    else:rect=np.s_[660:916,396:780]
    paths=packets(group)
    f=Field(paths=paths,rect=rect,curve=spline())
    assert len(f.t)==len(paths)
    xy=coords(f,nominal(),spline())
    print(group,len(f.t),round(f.t.min(),3),round(f.t.max(),3),xy.min(axis=0).round(2),xy.max(axis=0).round(2),flush=True)
    return f,xy
def measure(group,save=False):
    f,xy=block(group)
    if group=='L':
        dist=norm(xy-foreground(f))
        print('min foreground distance',dist.min(),flush=True)
    rank={'L':16,'I':9,'J':9,'K':9,'M':9}.get(group,7)
    rates=[0.,-4.,-8.,-12.,-16.]
    results=[]
    for flux in rates:
        if stop():raise SystemExit
        cube=f.a if flux==0. else f.inject(xy,np.array([flux]))
        p,q,_=process(cube,rank)
        if group=='L':
            for j,points in enumerate(foreground(f)):
                for x,y in points:
                    if not (-4<x<f.a.shape[2]+4 and -4<y<f.a.shape[1]+4):continue
                    iy,ix=np.ogrid[:f.a.shape[1],:f.a.shape[2]]
                    mark=(ix-x)**2+(iy-y)**2<3.1**2
                    p[j,mark]=q[j,mark]=0.
        s,n,v,w=sample(p,q,xy)
        results.append(dict(group=group,flux=-flux,score=s[0],n=n[0],positive=int(((v>0)&(w>.01)).sum())))
        if flux==0.:
            shifts=np.mgrid[-9:10,-9:10].reshape(2,-1).T*3.
            shifts=shifts[norm(shifts)>=6.]
            ctrl,nc,_,_=sample(p,q,xy+shifts[None])
            good=nc>=max(n[0]-3,len(f.t)//2)
            t=pd.DataFrame(dict(group=group,tdb=f.t,x=xy[:,0,0]+f.x,y=xy[:,0,1]+f.y,
                       signal=v[:,0],weight=w[:,0]))
            z=pd.DataFrame(dict(dx=shifts[:,0],dy=shifts[:,1],score=ctrl,n=nc,accepted=good))
            print('direct',round(s[0],3),n[0],'above',sum((ctrl>=s[0])&good),sum(good),flush=True)
            if save:
                target.mkdir(exist_ok=True)
                t.to_csv(target/(group+'-series.csv'),index=False)
                z.to_csv(target/(group+'-controls.csv'),index=False)
    a=pd.DataFrame(results)
    if save:a.to_csv(target/(group+'-flux.csv'),index=False)
    report(a)
    return a
def report(a):
    score=a.score.to_numpy()
    if np.all(np.diff(score)<0.) and score[0]>0.>score[-1]:
        rate=np.interp(0.,-score,a.flux)
        print(a.group.iloc[0],score.round(2),'zero',round(rate,3),'Kp proxy',round(25.15-2.5*np.log10(rate),3),flush=True)
    else:print(a.group.iloc[0],score.round(2),'no monotone crossing',flush=True)
def replay(groups):
    allrows=[]
    for group in groups:
        x=pd.read_csv(target/(group+'-series.csv'))
        a=pd.read_csv(target/(group+'-flux.csv'))
        report(a)
        w=x.weight.to_numpy();s=np.clip(x.signal.to_numpy(),-5.,5.)@w/norm(w)
        assert abs(s-a.score.iat[0])<1.e-4
        allrows.append(x)
    y=pd.concat(allrows,ignore_index=True)
    w=y.weight.to_numpy()
    val=np.clip(y.signal.to_numpy(),-5.,5.)*w
    print(groups,'weighted',val.sum()/norm(w),'positive',sum((y.signal>0)&(y.weight>.01)),'of',sum(y.weight>.01))
if __name__=='__main__':
    groups=sys.argv[1]
    if '--measure' in sys.argv:
        for g in groups:measure(g,True)
    replay(groups)
