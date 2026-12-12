"""Local translated-track null, conservative peak prefilter, no independence across dates assumed."""
from validate import *
from subtract import peaks
from pixels import path
from scipy.spatial import cKDTree

def present(h):return (cache/(path(h).split('/')[-1]+'.cut.fits')).exists() and (cache/(h['filefracday']+'.ref.fits')).exists()

def controls(group,frames,n=20000,product_fn=difference):
    rng=np.random.default_rng(19229); t=rng.uniform(0,2*np.pi,n); radius=np.sqrt(rng.uniform(12**2,41**2,n));shifts=radius[:,None]*np.stack([np.cos(t),np.sin(t)],axis=1)
    table=predictions(); valid=np.ones(n,bool);counts=np.zeros(n,int);hits=0; details=[]
    for h in frames:
        key=h['filefracday'];r=table.get(key);pos=np.array([float(r['pred_ra']),float(r['pred_dec'])] if r else [h['ra'],h['dec']]);lim=gate(r) if r else 4.
        p=product_fn(h);w=p[4]; sn=p[3]; candidates=peaks(h,p); candidates=candidates[candidates[:,2]>=5]
        coords=pos+shifts/np.array([3600*np.cos(np.deg2rad(pos[1])),3600]);xy=w.all_world2pix(coords,0)
        usable=(np.min(xy,axis=1)>6+lim)&(np.min(np.array(sn.shape[::-1])-1-xy,axis=1)>6+lim)
        # Search only where the reference exists (the smaller stamp can be 180 arcsec wide).
        usable&=np.max(abs(offset(coords,[h['ra'],h['dec']])),axis=1)<(81-lim)
        tree=cKDTree(candidates[:,3:5]); matches=tree.query(xy)[0]*1.012<=lim+.75
        valid&=usable;counts+=matches;hit=measure(h,p,pos,limit=lim);hits+=int(hit is not None)
        details.append(dict(ff=key,hit=hit is not None,peak_fraction=float(np.mean(matches[usable])),valid=int(usable.sum())))
    null=counts[valid];exceed=int((null>=hits).sum());print(group,hits,'of',len(frames),'null frequency',exceed,len(null),'mean',null.mean(),'max',null.max())
    return dict(observed=hits,frames=len(frames),draws=n,usable=int(valid.sum()),at_least_observed=exceed,plus_one_fraction=(exceed+1)/(len(null)+1),histogram=np.bincount(null,minlength=len(frames)+1).tolist(),by_frame=details)
if __name__=='__main__':
    groups={k:[h for h in v if present(h)] for k,v in zip(('training','validation'),split())}
    savejson('controls.json',{k:controls(k,v) for k,v in groups.items() if v})
