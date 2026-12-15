"""Coadd the PS1 residuals along a bounded family of June DECam solutions."""
from decam_difference import *
from sky import C
from pixels import unproject,project
def hypotheses(d,dr=.07,n=21,step=.33,reach=1.98):
    # Sky-plane velocity errors encoded in arcsec of displacement 32 days
    # from the fitted epoch. The projected distance is nearly constant.
    st,e,_=cloud(d,dr,n)
    x=arc(d)
    grid=np.arange(-round(reach/step),round(reach/step)+1)*step
    dx,dy=np.meshgrid(grid,grid)
    vel=np.column_stack([dx.ravel(),dy.ravel()])
    states=np.repeat(st,len(vel),axis=0)
    shifts=np.tile(vel,(len(st),1))
    dist=norm(states[:,:3])
    delta=((dist-1.)/(32.*AS))[:,None]*(shifts@x.b[:2,:])
    states[:,3:]+=delta
    states[:,:3]+=delta*dist[:,None]/C
    ok=negative(states)
    return states[ok],e,shifts[ok]
def pixels_for(s,e,x):
    v=predict(s,np.array([tdb(x.t)-e]),observer(np.array([x.t]),'F51'))[0][:,0]
    pos=np.column_stack(lonlat(v))
    return x.w.all_world2pix(pos,0,quiet=True)
def sample(x,p):
    y=p.T[::-1]
    ok=map_coordinates(x.valid.astype(float),y,order=1,mode='constant',cval=0.)>.999
    a=map_coordinates(x.score,y,order=1,mode='constant',cval=np.nan)
    return np.where(ok,a,np.nan)
def aggregate(values,x):
    # Limit the influence of individual residuals and avoid favoring gaps.
    w=np.array([np.clip(r.expected,1,4) for r in x])
    v=np.clip(values,-4,4)
    good=np.isfinite(v)
    n=good.sum(axis=1)
    a=np.nansum(v*w,axis=1)
    b=np.sqrt(np.maximum(1,good@(w*w)))
    score=np.where(n>=max(2,.52*len(x)),a/b,-np.inf)
    return score,n
def measure(x,d,dr=.14,n=13,step=.36,reach=1.8):
    s,e,q=hypotheses(d,dr,n,step,reach)
    print('states',len(s),'frames',len(x),flush=True)
    mat=np.empty((len(s),len(x)))
    for k in range(0,len(s),12000):
        v=s[k:k+12000]
        for j,f in enumerate(x):mat[k:k+len(v),j]=sample(f,pixels_for(v,e,f))
    scores,count=aggregate(mat,x)
    summary=pd.DataFrame(dict(idx=np.arange(len(s)),r=norm(s[:,:3]),dx=q[:,0],dy=q[:,1],score=scores,n=count))
    summary[cols]=s
    for day in sorted(set(int(r.t) for r in x)):
        mask=np.array([int(a.t)==day for a in x])
        summary['night'+str(day)]=aggregate(mat[:,mask],[a for a,h in zip(x,mask) if h])[0]
    b=summary.sort_values('score',ascending=False)
    b=b[np.isfinite(b.score)]
    if not len(b):return
    a=b.loc[~b.r.round().duplicated()]
    print(a.drop(columns=cols).head(12).round(3).to_string(index=False))
    print('best',np.round(mat[a.idx.iloc[0]],3),flush=True)
    return b,mat,e
if __name__=='__main__':
    q=verify()
    x=list(images(where))
    if x:measure(x,q)
