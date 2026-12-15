"""Free-position cross-check in two independent June filters."""
import twin
from ice import *
def native(key,rs):
    a,p,tr=extras(key,rs)
    lib=[];obs=[];sig=[];pos=[];amp=[]
    refs=[s for s in stars(a,p) if s[0]>60][:5]
    for im,e,t in zip(a,p,tr):
        f=peak(im,*(e+t+coords[key[0]]))
        i,j=np.rint(f[:2]).astype(int)
        pos.append(f[:2]-[i,j])
        obs.append(im[j+twin.Y,i+twin.X])
        amp.append(f[2])
        sig.append(1.4826*np.median(abs(im[j-25:j+26,i-25:i+26])))
        stamps=[]
        for _,x,y in refs:
            u,v,h=peak(im,*(e+[x,y]))[:3]
            s=ndi.map_coordinates(im,[twin.yy+v,twin.xx+u],order=3)
            stamps.append((s-np.median(s[~twin.mask]))/h)
        lib.append(ndi.spline_filter(np.median(stamps,axis=0)))
    return tuple(map(np.array,(obs,pos,lib,sig,amp)))
if __name__=='__main__':
    for key,rs in groups().items():
        if key[0].startswith('2009') and len(rs)==18:
            print(key,flush=True)
            data=native(key,rs)
            for ix in [np.arange(18),np.arange(9),np.arange(9,18)]:twin.solve(data,ix)
