"""2004 NT33 repeat-epoch checks. Fit a pair of elliptical Gaussian cores."""
from spectral import *
def loadobs(o):
    z=np.load(cache/(o+'.npz'))
    a=z['img'].astype(float)
    a[z['bad']]=np.nan
    h=fits.Header.fromstring(str(z['header']))
    return a,z['wave'],h
def image(a,w,lo,hi):
    return np.nanmedian(a[(w>=lo)&(w<hi)],axis=0)
def analyze(a):
    # Local subimage in the vicinity of the main source
    yy,xx=np.indices(a.shape)
    inner=np.hypot(yy-len(a)//2,xx-a.shape[1]//2)<7
    j,i=np.unravel_index(np.where(inner,ndi.gaussian_filter(np.nan_to_num(a),.55),-np.inf).argmax(),a.shape)
    f=a[j-7:j+8,i-7:i+8]
    y,x=np.mgrid[-7:8,-7:8]
    bkg=np.nanmedian(f)
    f=(f-bkg)/(f[7,7]-bkg)
    use=np.isfinite(f)&(np.hypot(x,y)<=6)
    def err(p):
        u,v,h,s,t,r,b=p[:7]
        def star(dx,dy):
            X=(x-u-dx)/s;Y=(y-v-dy)/t
            return np.exp(-.5*(X*X+Y*Y-2*r*X*Y)/(1-r*r))
        m=b+h*star(0,0)
        if len(p)>7:m+=p[7]*h*star(*p[8:])
        return (m-f)[use]
    lo=[-1,-1,.1,.4,.4,-.6,-.1];hi=[1,1,3,2,2,.6,.1]
    one=least_squares(err,[0,0,1,.8,.8,0,0],bounds=(lo,hi),loss='soft_l1',f_scale=.03)
    candidates=[]
    for theta in np.arange(12)*np.pi/6:
        p=[*one.x,.08,2.7*np.cos(theta),2.7*np.sin(theta)]
        candidates.append(least_squares(err,p,bounds=(lo+[0,-5,-5],hi+[1,5,5]),loss='soft_l1',f_scale=.03))
    two=min(candidates,key=lambda a:a.cost)
    return np.array([i+two.x[0],j+two.x[1],*two.x[7:],np.hypot(*two.x[8:]),one.cost,two.cost])
if __name__=='__main__':
    for o in ['jw02418-o124_t042_nirspec_prism-clear','jw04627-o002_t001_nirspec_g395m-f290lp']:
        if not (cache/(o+'.npz')).exists():continue
        a,w,h=loadobs(o)
        print(o,h['MT_RA'],h['MT_DEC'])
        for l,r in (bands+[(.9,2.4)] if w[0]<1 else [(3.3,3.8),(3.8,4.2),(4.4,4.9),(3.4,4.9)]):
            m=image(a,w,l,r)
            print(l,r,np.round(analyze(m),5),flush=True)
