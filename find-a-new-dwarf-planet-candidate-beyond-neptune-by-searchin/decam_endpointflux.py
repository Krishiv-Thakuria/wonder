"""Fixed-position matched photometry on held-out S30 pixels with local control offsets."""
from decam_endpointpixels import *
from canfind_profile import observer,tdb,predict,vec,lonlat,statecols,AS,norm,unit
from scipy.ndimage import gaussian_filter,map_coordinates
from pixels import mad
def at(im,x,y):
    return map_coordinates(im,[np.asarray(y),np.asarray(x)],order=1,mode='constant',cval=np.nan)
def inspect(r,p,s,refs,offsets):
    f=p/f'{r.expnum}.fits'
    with fits.open(f,checksum=True) as hd:
        h=hd[0].header
        assert int(h['EXPNUM'])==r.expnum and hd[0].verify_checksum()==1
        assert h['EXTCHECK']==1
        w=WCS(h,naxis=2)
        v=hd[0].data.astype(float)
    mid=np.array([r.mid])
    u=predict(s[statecols].to_numpy(),tdb(mid)-s.epoch.iloc[0],observer(mid,'W84'))[0][:,0]
    center=unit(u.mean(axis=0))
    span=max(AS*norm(u-center))
    ra,dec=lonlat(center)
    assert AS*norm(vec(r.pra,r.pdec)-center)<.002
    sigma=r.fwhm/.263/2.355
    rd=np.array([ra,dec])+offsets/3600./np.array([np.cos(np.radians(dec)),1.])
    x,y=w.all_world2pix(rd,0,quiet=True).T
    good=np.isfinite(v)&(v!=0)
    z=np.where(good,v-np.median(v[good]),0.)
    smooth=gaussian_filter(z,sigma)-gaussian_filter(z,4.5*sigma)
    # The same angular offsets on every exposure, avoiding the target.
    q=at(smooth,x,y)
    response=1/(4*np.pi*sigma**2)-1/(2*np.pi*sigma**2*(1+4.5**2))
    flux=(q-np.nanmedian(q[1:]))/response
    err=mad(flux[1:][np.isfinite(flux[1:])])
    sn=flux/err
    nearby=refs[(refs.exposure==r.exposure)&(refs['flags']==0)&(refs.magerr_auto<.17)&
                refs.fwhm.between(.6*r.fwhm,1.45*r.fwhm)&refs.mag_auto.between(17.,23.6)]
    zp=np.nan
    if len(nearby):
        rx,ry=w.all_world2pix(nearby[['ra','dec']].to_numpy(),0,quiet=True).T
        vf=(at(smooth,rx,ry)-np.nanmedian(q[1:]))/response
        sel=(vf>3.*err)&(np.minimum(rx,ry)>15)&(np.minimum(v.shape[1]-rx,v.shape[0]-ry)>15)&(np.hypot(rx-x[0],ry-y[0])>14)
        cal=nearby.mag_auto.to_numpy()[sel]+2.5*np.log10(vf[sel])
        if len(cal):zp=np.median(cal)
    else:cal=[]
    model=10**(.4*(zp-24.02))/err
    # Report nearby maxima separately from the predicted center.
    row,col=np.mgrid[-5:6,-5:6]
    near=at(smooth,x[0]+col,y[0]+row)
    near=(near-np.nanmedian(q[1:]))/response/err
    peak=np.max(near[np.hypot(col,row)<3.1])
    print(r.expnum,'night',r.night,'spread',round(span,3),'center',round(sn[0],3),'peak',round(peak,3),
          'cal',len(cal),'rough expected',round(model,3),'exceed',int(np.sum(sn[1:]>=sn[0])),'of',len(sn)-1,flush=True)
    return dict(expnum=r.expnum,night=r.night,spread=span,peak=peak,err=err,cal=len(cal),zp=zp,expected=model),sn
def report(w):
    p=w/'chips'
    d=pd.read_csv(w/'pixels.csv')
    s=pd.read_csv(w/'family.csv')
    f=p/'references.csv.gz'
    refs=pd.read_csv(f) if f.exists() else pd.DataFrame(columns=['exposure','flags','magerr_auto','mag_auto','fwhm'])
    if (p/"ref2.csv.gz").exists():refs=pd.concat([refs,pd.read_csv(p/"ref2.csv.gz")]).drop_duplicates("measid")
    offsets=np.mgrid[-25:26:1.6,-25:26:1.6].reshape(2,-1).T
    g=norm(offsets)
    off=np.vstack([[0.,0.],offsets[(g>6)&(g<25)]])
    out=[]
    for r in d.itertuples():
        if r.used or not (p/f'{r.expnum}.fits').exists():continue
        a,sn=inspect(r,p,s,refs,off)
        out.append(dict(**a,**{f's{k}':v for k,v in enumerate(sn)}))
    t=pd.DataFrame(out)
    if not len(t):return
    t.to_csv(p/'results.csv.gz',index=False)
    for night,y in t.groupby('night'):
        val=y[[f's{k}' for k in range(len(off))]].mean().to_numpy()
        print('night',night,'exposures',len(y),'center',round(val[0],3),'shifted exceed',sum(val[1:]>=val[0]),'of',len(val)-1)
    return t
if __name__=='__main__':report(area/'4'/'106231_13010'/'broad')
