"""Independently measure the two signs of a W84 difference and predict the middle image."""
from decam_june1557 import *
from scipy.optimize import least_squares
from orbit import Fit

def pulse(data,u,v,side=7):
    i,j=round(float(u)),round(float(v))
    z=data[j-side:j+side+1,i-side:i+side+1]
    y,x=np.indices(z.shape)-side
    def model(p):
        x0,y0,amp,width,sky,gx,gy=p
        return sky+x*gx+y*gy+amp*np.exp(-.5*((x-x0)**2+(y-y0)**2)/width**2)
    def fun(p):
        return (model(p)-z).ravel()
    b=least_squares(fun,[0.,0.,z.max()-np.median(z),2.85,np.median(z),0.,0.],
        loss='soft_l1',x_scale='jac',bounds=([-4.,-4.,0.,1.1,-np.inf,-np.inf,-np.inf],[4.,4.,np.inf,5.3,np.inf,np.inf,np.inf]))
    assert b.success
    a=b.x
    return dict(x=i+a[0],y=j+a[1],amp=a[2],width=a[3],sky=a[4],gx=a[5],gy=a[6],scatter=robust(fun(a))[1])

def read_pair(p=folder):
    a,w,h1,v1=load(p,452575)
    b,w2,h2,v2=load(p,452593)
    t=np.array([h1['MJD'],h2['MJD']])
    s,loc=family(p,t,w)
    b,valid,x,y=warp(b,a,[w,w2])
    valid&=v1&(at(v2.astype(float),x,y)>.99)
    valid=minimum_filter(valid.astype(int),size=33,mode='constant')>0
    d,m,n,k=subtract(a,b,valid,h1['FWHM']/.263/2.355,h2['FWHM']/.263/2.355)
    return w,t,s,loc,d,m,n,valid

def signs(d,loc):
    x,y=np.moveaxis(loc,-1,0)
    return np.minimum(at(d,x[...,0],y[...,0]),-at(d,x[...,1],y[...,1]))

def peaks(p=folder):
    w,t,s,loc,d,m,n,valid=read_pair(p)
    a=signs(d,loc)
    j=a.argmax()
    print('peak',j,s.iloc[j][['r','H']].round(4).to_dict(),a[j],flush=True)
    # Compare against displacements of the same vector at every other valid pixel.
    y,x=np.where(valid)
    xy=np.c_[x,y]
    gap,q=cKDTree(loc[:,0]).query(xy)
    pair=xy[:,None]+loc[q]-loc[q,0:1]
    ok=(at(valid.astype(float),*pair[:,1].T,0)>.5)
    score=signs(d,pair)
    print('off-path >=',a[j],sum((score>=a[j])&ok&(gap>6.)),sum(ok&(gap>6.)))
    u=np.array([pulse(sign*d,*v) for v,sign in zip(loc[j],[1,-1])])
    r=pd.DataFrame(u.tolist())
    ra,dec=w.all_pix2world(r[['x','y']].to_numpy(),0).T
    r=r.assign(mjd=t,ra=ra,dec=dec,expnum=[452575,452593],sig=.16,code='W84',objectid='june')
    print(r.round(7).to_string(index=False))
    print('offsets',r[['x','y']].to_numpy()-loc[j])
    return r,s.iloc[j]

def position(p=folder,save=False):
    b,r=peaks(p)
    y=pd.read_csv(p/'may.csv' if (p/'may.csv').exists() else p.parent/'add'/'motion.csv')
    x=pd.concat([y,b],ignore_index=True).assign(code='W84')
    f=Fit(x.mjd,'W84',x.ra,x.dec,x.sig,epoch=r.epoch,limits=(53000.,62000.)).solve(r[statecols].to_numpy(float))
    print('rms',f.rms,'chi',f.chi2,'orbit',{k:round(float(v),5) for k,v in elements(f.state).items()})
    q=pd.read_csv(p/'forecast.csv').sort_values('mid')
    uv,c,_=f.predict(q.mid.to_numpy(),'W84')
    q['ra0'],q['dec0']=uv.T
    q['major']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    print(q[['expnum','mid','ra0','dec0','major']].round(7).to_string(index=False))
    if save:
        x.to_csv(p/'both.csv',index=False)
        q.to_csv(p/'predicted.csv',index=False)
        pd.DataFrame([dict(epoch=r.epoch,**dict(zip(statecols,f.state)))]).to_csv(p/'state.csv',index=False)
    return x,f,q

if __name__=='__main__':position(save=True)
