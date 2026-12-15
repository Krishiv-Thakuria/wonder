from ground import *
coords={'2009-06-24':(-47,-16),'2009-08-06':(-69,-6),'2011-08-16':(-42,-9)}
def stars(a,p):
    y,x=np.mgrid[-270:271,-270:271]
    stack=np.median([ndi.map_coordinates(im,[y+v,x+u],order=1) for im,(u,v) in zip(a,p)],axis=0)
    b=ndi.gaussian_filter(stack,1.5)
    j,i=np.where((b==ndi.maximum_filter(b,15))&(b>24)&(b<1500))
    return sorted([(round(float(b[J,I])),I.item()-270,J.item()-270) for J,I in zip(j,i)],reverse=True)
def printshapes(a,p,offset):
    fits=np.array([peak(im,*(e+offset)) for im,e in zip(a,p)])
    k=2*np.sqrt(2**.4-1)*.1162
    print('offset',offset,'peak,widths,rho',np.round(np.median(fits[:,2:6],axis=0)*[1,k,k,1],3),'start/end',np.round((fits[:,:2]-p)[[0,-1]],2))
if __name__=='__main__':
    for key,rs in groups().items():
        if key[1]!='J':continue
        a,p,tr=align(key,rs)
        st=stars(a,p)
        print(key,st[:10])
        for val,x,y in st[:4]:printshapes(a,p,[x,y])
        printshapes(a,p+tr,coords[key[0]])
