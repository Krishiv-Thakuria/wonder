"""Measure two independent predictions on DECam using local photometric standards."""
from reflex_mosaic import *
from reflex_screen import load
from shutil import copyfile
stored=Path('measurements')/'mosaics'
def freeze(tag):
    stored.mkdir(exist_ok=True)
    k,num=tag.split('-')
    obs=pd.read_csv(dest/k/'plan.csv')
    obs[obs.expnum==int(num)].to_csv(stored/(tag+'-plan.csv'),index=False)
    for ext in ['.csv','.npz']:
        copyfile(folder/(tag+ext),stored/(tag+ext))
    for k in pd.read_csv(folder/(tag+'.csv')).key:
        copyfile(folder/(k+'-stars.csv'),stored/(k+'-stars.csv'))
def response(im,width):
    z=im-np.nanmedian(im)
    return gaussian_filter(z,width)-gaussian_filter(z,4.5*width)
def calibrate(r,im,magnitude):
    b=pd.read_csv(stored/(r.key+'-stars.csv'))
    width=r.fwhm/.263/2.355
    y,x=np.indices(im.shape)
    dist=np.hypot(y-r.y,x-r.x)
    h=response(im,width)
    region=(dist<66)&(dist>14)&np.isfinite(h)&(im!=0)
    zero=np.median(h[region])
    scatter=mad(h[region])
    s=(h-zero)/scatter
    assert np.all(np.isfinite(s[dist<10])) and (im[dist<10]!=0).all()
    val=s[round(r.y),round(r.x)]
    peak=s[dist<max(.45,2.5*r.sigma)/.263].max()
    # Use the nominal chip orientation only for cross-matching. The
    # predicted location itself comes from the original distorted WCS.
    b['px']=r.x-(b.dec-r.dec)*3600/.263
    b['py']=r.y+(b.ra-r.ra)*np.cos(np.deg2rad(r.dec))*3600/.263
    phot=[]
    for a in b.itertuples():
        if not (a.ndet>10 and a.flags==0 and a.rerr<.04 and a.rmag<22.8):continue
        if min(a.px,a.py,im.shape[0]-a.py,im.shape[1]-a.px)<5:continue
        d=np.hypot(x-a.px,y-a.py)
        j,i=np.unravel_index(np.argmax(np.where(d<3.2,s,-np.inf)),s.shape)
        equiv=s[j,i]*10**(.4*(a.rmag-magnitude))
        phot.append(dict(id=a.id,mag=a.rmag,star=a.class_star,dx=i-a.px,dy=j-a.py,peak=s[j,i],expected=equiv))
    cat=pd.DataFrame(phot)
    print(r.key,'predicted mag',round(magnitude,3),'center peak',round(val,3),round(peak,3),flush=True)
    print(cat.round(3).to_string(index=False),flush=True)
    if not len(cat):return
    expect=cat.expected.median()
    # Inject one source at a time at 15-pixel intervals across the
    # measured sky. Reuse the exact same filter and point-source width.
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
                scores.append((response(image,width)[j,i]-zero)/scatter)
            rows.append([s[j,i]]+scores)
    z=np.asarray(rows)
    print('expected',round(expect,3),'sites',len(z),'above five before / nominal / 0.5 mag fainter',np.sum(z>5,axis=0),
        'medians',np.median(z,axis=0).round(3),flush=True)
    return val,peak,cat,z
def check():
    t=load('fits')
    b=load('positions')
    seeds=load('seeds')
    table=pd.read_csv(stored/'12-890766.csv')
    with np.load(stored/'12-890766.npz') as data:
        for r in table.itertuples():
            y=b[(b.tile==12)&(b.trial==r.trial)].sort_values('mjd')
            s=seeds[(seeds.tile==12)&(seeds.trial==r.trial)].iloc[0]
            a=t[(t.tile==12)&(t.trial==r.trial)].iloc[0]
            f=solve(y,s)
            assert abs(a.rms-f.rms)<.0001
            rd,c,_=f.predict(np.array([r.mid]),'W84')
            miss=AS*norm(vec(*rd[0])-vec(r.ra,r.dec))
            assert miss<.003 and abs(np.linalg.eigvalsh(c[0])[1]**.5-r.sigma)<.005
            print('trial, rms, r, H, gap, sigma',np.round([r.trial,a.rms,a.r,a.H,min(abs(y.mjd-r.mid)),r.sigma],4))
            val,peak,cat,z=calibrate(r,data[r.key].astype(float),y.V.median()-bands[r.filter])
            assert peak<1.1 and len(cat)>=3 and (z[:,1]>5).sum()>=75
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze('12-890766')
    check()
