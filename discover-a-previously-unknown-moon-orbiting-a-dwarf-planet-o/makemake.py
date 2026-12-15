"""Compare both 2015 visits with reference PSF subtraction."""
from search import *
def load():
    out=[]
    for key,rs in group(['MAKEMAKE']).items():
        if not key[1].startswith('icoh'): continue
        frames=[]
        y,x=np.mgrid[-64:65,-64:65]
        for r in rs:
            if r['t_exptime']!=725:continue
            a,cd,(u,v),*_=locate(r)
            frames.append(ndi.map_coordinates(a,[y+v,x+u],order=1))
        assert len(frames)==6
        out.append((key,cd,np.array(frames)))
    assert len(out)==2
    return out
if __name__=='__main__':
    visits=load()
    for i,(key,cd,ims) in enumerate(visits):
        ref=np.median(visits[1-i][2],axis=0)
        d=ims-ref
        yy,xx=np.mgrid[-64:65,-64:65]
        d[:,np.hypot(xx,yy)<12]=0
        s=score(np.median(d,axis=0))
        print(key)
        for val,x,y in peaks(s,13,55)[:5]:
            print('%.2f (%d,%d) %.3f arcsec'%(val,x,y,np.linalg.norm(cd@[x,y])),np.round(d[:,64+y,64+x],1))
