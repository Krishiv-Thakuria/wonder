"""Use repeated reference objects across one DECam mosaic for signal injections."""
from reflex_chiptest import response, np, pd, mad
def measurement(im,r):
    width=r.fwhm/.263/2.355
    y,x=np.indices(im.shape)
    dist=np.hypot(y-r.y,x-r.x)
    h=response(im,width)
    region=(dist<66)&(dist>14)&np.isfinite(h)&(im!=0)
    zero=np.median(h[region])
    scatter=mad(h[region])
    assert np.all(np.isfinite(h[dist<10])) and (im[dist<10]!=0).all() and scatter>0
    return h-zero,scatter,dist,width
def standards(archive,tag):
    t=pd.read_csv(archive/(tag+'.csv'))
    phot=[]
    with np.load(archive/(tag+'.npz')) as data:
        for r in t.itertuples():
            b=pd.read_csv(archive/(r.key+'-stars.csv'))
            im=data[r.key].astype(float)
            h,scatter,dist,width=measurement(im,r)
            y,x=np.indices(im.shape)
            for a in b.itertuples():
                if not (a.ndet>=8 and a.flags==0 and a.rerr<.06 and a.rmag<22.8):continue
                px=r.x-(a.dec-r.dec)*3600/.263
                py=r.y+(a.ra-r.ra)*np.cos(np.deg2rad(r.dec))*3600/.263
                if min(px,py,im.shape[0]-py,im.shape[1]-px)<6:continue
                d=np.hypot(x-px,y-py)
                j,i=np.unravel_index(np.argmax(np.where(d<3.2,h,-np.inf)),h.shape)
                equiv=h[j,i]*10**(.4*(a.rmag-22))
                phot.append(dict(id=a.id,key=r.key,chip=r.chip,mag=a.rmag,star=a.class_star,dx=i-px,dy=j-py,
                       peak=h[j,i]/scatter,equiv=equiv))
    cat=pd.DataFrame(phot).drop_duplicates('id')
    # No target information enters the zero point. Reject displaced
    # calibrators and use the median in detector units for r=22.
    cat['used']=np.hypot(cat.dx,cat.dy)<2.2
    print(cat.round(3).to_string(index=False))
    c=cat[cat.used]
    print('r=22 response',len(c),c.chip.nunique(),np.percentile(c.equiv,[16,50,84]))
    return c
def inject(r,im,magnitude,c):
    h,scatter,dist,width=measurement(im,r)
    s=h/scatter
    val=s[round(r.y),round(r.x)]
    peak=s[dist<max(.45,2.5*r.sigma)/.263].max()
    expect=c.equiv.median()*10**(.4*(22-magnitude))/scatter
    psf=np.exp(-.5*(dist/width)**2)
    scale=response(psf,width)[round(r.y),round(r.x)]
    rows=[]
    for dy in range(-60,61,15):
        for dx in range(-60,61,15):
            if dx==dy==0:continue
            j,i=round(r.y)+dy,round(r.x)+dx
            if min(j,i,len(im)-j,im.shape[1]-i)<12:continue
            source=np.roll(psf,(dy,dx),axis=(0,1))
            scores=[]
            for fraction in [1.,10**(-.4*.5)]:
                image=im+source*(fraction*expect*scatter/scale)
                scores.append(s[j,i]+(response(image,width)[j,i]-response(im,width)[j,i])/scatter)
            rows.append([s[j,i]]+scores)
    return val,peak,expect,np.asarray(rows)
