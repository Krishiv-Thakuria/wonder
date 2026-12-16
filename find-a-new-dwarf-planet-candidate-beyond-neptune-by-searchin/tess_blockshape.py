"""Re-examine fixed trajectories on held frames using local spatial contrast."""
from tess_quiet import *
from scipy.ndimage import gaussian_filter
def highpass(t,image):
    t,a,wt,ref=clean(t,image,10)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for axis in (1,2):
            a-=np.nan_to_num(np.nanmedian(np.where(wt>0,a,np.nan),axis=axis,keepdims=True))
    # Local sky around each pixel in the same exposure.
    soft=np.minimum(wt,.95*np.median(wt[wt>0]))
    b=gaussian_filter(soft*a,(0,2.2,2.2))
    w=gaussian_filter(soft,(0,2.2,2.2))
    a-=b/np.maximum(w,.01)
    # Keep the same temporal split, inverse variances and bin cuts.
    u,h,v,n=bins(t,*smooth(a,wt),interval=.235)
    return trim(u,h,v,n)
def check_shape(field):
    p,chunks,w,sha=product_for(field)
    q=pd.read_csv(p/'quiet.csv')
    q=q[q.coherent].copy()
    if not len(q):return
    t,h,v,n=trim(*chunks[0])
    loc=trajectory('Sedna' if field<0 else '2022 TW58')
    xy,r,paths=tracks(t,w,h.shape[1:],1.,loc)
    x,data,w,verified=read(field)
    assert sha==verified
    held=np.floor((x-x.min())/.83).astype(int)%3==1
    u,l,m,k=highpass(x[held],data[held])
    rows=[]
    for s in q.itertuples():
        dt=(t-t[0])/(t[-1]-t[0])
        tr=s.direction*paths[s.index]+[s.x,s.y]+(1-dt[:,None])*[s.dx1,s.dy1]+dt[:,None]*[s.dx2,s.dy2]
        path=CubicSpline(t,tr,axis=0)(u)
        sky=w.all_pix2world(path[[0,len(u)//2,-1]],0).ravel()
        np.testing.assert_allclose(sky,[s.ra0,s.dec0,s.ram,s.decm,s.ra1,s.dec1],atol=1.e-7,rtol=0)
        meas=measure(u,l,m,path)
        seg=[meas['seg'+str(i)] for i in range(5)]
        # Compare the central trace with its nearest parallel neighborhoods.
        offsets=np.array([[0,0],[0,-2],[0,2],[-2,0],[2,0],[0,-4],[0,4],[-4,0],[4,0]])
        num,den=estimate(l,m,path[:,None,:]+offsets)
        total=score(num,den)
        rel=total[0]-np.max(total[1:])
        entry=dict(field=field,direction=s.direction,rank=s.rank,x=s.x,y=s.y,validation=s.validation,
            filtered=meas['total'],positive=sum(v>0 for v in seg),minimum=min(seg),controls=meas['controls'],
            exceed=meas['exceed'],local_excess=rel,**dict(zip(['core','ym','yp','xm','xp','ymm','ypp','xmm','xpp'],total)))
        rows.append(entry)
    z=pd.DataFrame(rows)
    z.to_csv(p/'contrast.csv',index=False)
    print(z.iloc[:,:13].round(3).to_string(index=False),flush=True)
    return z
if __name__=='__main__':
    for arg in sys.argv[1:]:check_shape(int(arg))
