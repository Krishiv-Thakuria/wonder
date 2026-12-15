"""Additional filters, independently registered using field stars."""
from groundfit import *
def extras(key,rs):
    fn=cache/(key[0]+key[1]+'.npz')
    if fn.exists():
        d=np.load(fn)
        return [d[k] for k in ['a','p','tr']]
    a,p=load(rs)
    k0=(key[0],'J',30.001)
    ref=groups()[k0][0]
    tr=motion([ref]+rs)[1:]
    anchor=anchors[key[0]]
    q=np.array([peak(im,*(e+anchor))[:2]-anchor for im,e in zip(a,p)])
    np.savez(fn,a=a,p=q,tr=tr)
    return a,q,tr
if __name__=='__main__':
    for key,rs in groups().items():
        if key[0][:4]!='2009' or key[1]=='J':continue
        a,p,tr=extras(key,rs)
        co=coords[key[0]]
        y,x=np.mgrid[-25:26,-25:26]
        stack=np.median([ndi.map_coordinates(im,[y+v,x+u],order=1) for im,(u,v) in zip(a,p+tr+co)],axis=0)
        b=ndi.gaussian_filter(stack,1.45)
        print(key,len(rs),'stars',stars(a,p)[:5],'center peaks',maxima(stack,4),'noise',np.median(abs(b))*1.4826,flush=True)
