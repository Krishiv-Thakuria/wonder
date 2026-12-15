"""Extra filter test fixing the June J-band direction before measuring."""
from ice import *
from gemtest import cut,normalized,projection,inner
def diagnostic(key,rs):
    a,p,tr=extras(key,rs)
    coords0=coords[key[0]]
    refs=[s for s in stars(a,p) if s[0]>60][:5]
    rng=np.random.default_rng(234)
    offsets=rng.uniform(-220,220,(1500,2))
    y,x=np.mgrid[-10:11,-10:11]
    lib=[];samples=[];blank=[];flux=[]
    for im,e,t in zip(a,p,tr):
        lib.append([normalized(cut(im,peak(im,*(e+[i,j]))[:2])) for _,i,j in refs])
        obs=peak(im,*(e+t+coords0))
        patch=cut(im,obs[:2])
        samples.append(patch)
        flux.append(obs[2]/np.median(np.max(lib[-1],axis=(1,2))))
        blank.append(ndi.map_coordinates(im,[y+offsets[:,1,None,None]+e[1]+t[1],x+offsets[:,0,None,None]+e[0]+t[0]],order=3,prefilter=False))
    lib=np.array(lib)
    blank=np.array(blank).transpose(1,0,2,3)
    scale=np.median(abs(blank),axis=(0,2,3))*1.4826
    blank=blank[np.max(abs(blank)/scale[None,:,None,None],axis=(1,2,3))<9][:512]
    flux=np.clip(flux,0,np.median(flux)*1.5)
    print(key,len(blank),len(refs),'amplitudes',np.round(flux),flush=True)
    for drop in range(len(refs)):
        _,H,scale,vec=projection(np.delete(lib,drop,axis=1),flux,blank)
        point=np.argmin(np.linalg.norm(vec-[.77,-2.39],axis=1))
        model=H[:,point]/scale[:,None]
        def score(f):
            return np.sum(f[:,:,inner]*model/scale[None,:,None],axis=(1,2))/np.sum(model**2)
        q=score(np.array(samples)[None])[0]
        z=score(blank+lib[:,drop]*flux[:,None,None])
        print(drop,'q',round(q,4),'null',np.round(np.quantile(z,[.05,.5,.95]),3),'tail',sum(z>=q),len(z),flush=True)
if __name__=='__main__':
    for key,rs in groups().items():
        if key[0]=='2009-06-24' and key[1]!='J':diagnostic(key,rs)
