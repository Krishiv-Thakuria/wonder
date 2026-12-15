"""Four-frame WFC3 discovery survey with cross-target PSF subtraction."""
from survey import survey
from search import *
k=62
y,x=np.mgrid[-k:k+1,-k:k+1]
dist=np.hypot(x,y)
def register(rs):
    positions=[]
    for r in rs:
        img,cd,e,c=read(r)
        # Each exposure has a different detector offset. Identify a repeated object.
        if min(*e,img.shape[1]-e[0],img.shape[0]-e[1])<45:return
        positions.append((img,cd,e))
    patch=np.mgrid[-38:39,-38:39]
    stack=np.stack([ndi.map_coordinates(img,patch+e[::-1,None,None],order=1) for img,cd,e in positions])
    smooth=ndi.gaussian_filter(np.median(stack,axis=0),.95)
    j,i=np.unravel_index(smooth.argmax(),smooth.shape)
    cubes=[]; params=[]
    for img,cd,e in positions:
        u,v=e+[i-38,j-38]
        if min(u,v,img.shape[1]-u,img.shape[0]-v)<k+1:return
        pos,amp,w,res=fit(img,u,v)
        params.append([*(pos-e),amp,w,res])
        f=ndi.map_coordinates(img,[pos[1]+y,pos[0]+x],order=1)
        cubes.append(f-np.median(f[dist>45]))
    return np.array(cubes),np.array(params),cd
def catalog():
    g=defaultdict(list)
    for r in survey():
        if (cache/(r['obs_id']+'.bin')).exists():g[r['target_name']].append(r)
    for name,rs in g.items():
        if len(rs)!=4:continue
        p=register(rs)
        if p is None:print('outside',name);continue
        f,pars,cd=p
        d=np.max(np.std(pars[:,:2],axis=0))
        if d>.5 or np.any((pars[:,3]<1.)|(pars[:,3]>2.6)) or pars[:,2].min()<250:
            print('reject',name,np.round(pars,1).tolist());continue
        scale=np.sum(np.where(dist<4,f,0),axis=(1,2))
        yield name,f,scale,cd,pars
def assess(f,scale,ref):
    z=np.array([score(np.where(dist>=3,a-b*ref,0)) for a,b in zip(f,scale)])
    # Demand repeatability. Drop the largest pixel score and cap the second.
    l=np.sort(z,axis=0)
    return (l[0]+l[1]+np.minimum(l[2],l[1]+2))/np.sqrt(3),z
def run(cat):
    templates=np.stack([np.median(f/scale[:,None,None],axis=0) for _,f,scale,_,_ in cat])
    for i,(name,f,scale,cd,pars) in enumerate(cat):
        ref=np.median(np.delete(templates,i,axis=0),axis=0)
        s,z=assess(f,scale,ref)
        cand=peaks(s,4,57)
        print(name,'offset',np.round(pars[:,:2].mean(axis=0),2),'peak',round(float(cand[0][0]),2),flush=True)
        for v,u,w in cand:
            if v<5:break
            print('candidate',name,round(float(v),2),int(u),int(w),np.round(cd@[u,w],3),np.round(z[:,k+w,k+u],1),flush=True)
if __name__=='__main__':run(list(catalog()))
