"""Follow the secondary peak in 2015 SO20 independently of the central peak."""
from leads import *
def fitpeak(a,u,v):
    y,x=np.indices(a.shape)
    good=(np.hypot(x-u,y-v)<3.5)&np.isfinite(a)
    def error(p):
        i,j,h,s,t,r,b=p
        X=(x-i)/s;Y=(y-j)/t
        return (h*np.exp(-.5*(X*X+Y*Y-2*r*X*Y)/(1-r*r))+b-a)[good]
    m=np.max(a[good])-np.median(a[good])
    p=least_squares(error,[u,v,m,1,1,0,np.median(a[good])],bounds=([u-2,v-2,0,.35,.35,-.65,-np.inf],[u+2,v+2,5*m,3,3,.65,np.inf]),loss='soft_l1',f_scale=.06*m)
    return p.x
def check():
    out=[];sky=[]
    for n,o in members('2015SO20'):
        a,w,h=loadobs(o)
        loc=np.array([h['MT_RA'],h['MT_DEC']])
        sky.append(loc)
        d=(loc-sky[0])*36000*[np.cos(np.deg2rad(loc[1])),-1]
        m=image(a,w,.9,2.4)
        y,x=np.indices(m.shape)
        v,u=np.unravel_index(np.where(np.hypot(x-m.shape[1]//2,y-len(m)//2)<7,m,-np.inf).argmax(),m.shape)
        vals=[]
        for lo,hi in bands[:4]:
            b=image(a,w,lo,hi)
            s=fitpeak(b,u,v)
            t=fitpeak(b,u-6+d[0],v+7.5+d[1])
            vals.append(t[:2]-s[:2])
            print(o,lo,'relative center, peak ratio, widths',np.round(np.r_[vals[-1],t[2]/s[2],s[3:5],t[3:5]],3))
        out.append(np.median(vals,axis=0))
    shift=(np.array(sky)-sky[0])*36000*[np.cos(np.deg2rad(sky[0][1])),-1]
    print('change from first',np.round(out-out[0],3),'expected background',np.round(shift,3))
    for name,d in [('co-moving',np.zeros_like(shift)),('stationary',shift)]:
        z=out-d
        print(name,'rms pixels',np.sqrt(np.mean((z-z.mean(axis=0))**2)))
if __name__=='__main__':check()
