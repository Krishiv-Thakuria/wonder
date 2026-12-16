"""Measure flux along fixed tracks with control paths at constant angular offsets."""
from decam_endpointforecast import *
def response(p,r,dirs,off):
    with fits.open(p/f'{r.expnum}.fits') as hd:
        h=hd[0].header
        assert h['EXTCHECK']==1 and hd[0].verify_checksum()==1 and h['EXPNUM']==r.expnum
        w=WCS(h,naxis=2)
        im=hd[0].data.astype(float)
    sigma=r.fwhm/.263/2.355
    good=np.isfinite(im)&(im!=0.)
    z=np.where(good,im-np.median(im[good]),0.)
    smooth=gaussian_filter(z,sigma)-gaussian_filter(z,4.5*sigma)
    bg=smooth[19:-19:5,19:-19:5]
    ra,dec=lonlat(dirs)
    rd=np.array([ra,dec]).T[:,None,:]+off[None,:,:]/3600./np.column_stack([np.cos(np.radians(dec)),np.ones(len(dec))])[:,None,:]
    xy=w.all_world2pix(rd.reshape(-1,2),0,quiet=True).reshape(rd.shape)
    x,y=np.moveaxis(xy,2,0)
    val=(at(smooth,x,y)-np.median(bg))/mad(bg.ravel())
    keep=(x>14)&(y>14)&(x<im.shape[1]-15)&(y<im.shape[0]-15)
    return np.where(keep,val,np.nan)
def setpaths(w):
    d=pd.read_csv(w/'pixels.csv')
    z=plan(w)
    loc={}
    for label,nums in [('other',[891068,891069,891070]),('chips',[891453,891454])]:
        for i in nums:loc[i]=w/label
    for i in d[(d.night==58724)&~d.used].expnum:
        if (w/'chips'/f'{i}.fits').exists():loc[i]=w/'chips'
    for i in z.expnum:
        if (w/'forecast'/f'{i}.fits').exists():loc[i]=w/'forecast'
    y=d[d.expnum.isin(loc)].sort_values('mid').copy()
    y['selection']=np.where(y.expnum.isin(z.expnum),'new','search')
    return y,loc

def samples(s,y,loc,off):
    t=y.mid.to_numpy()
    u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0]
    return np.stack([response(loc[r.expnum],r,u[:,i],off) for i,r in enumerate(y.itertuples())],axis=0)

def controls():
    d=np.mgrid[-18:18.1:1.5,-18:18.1:1.5].reshape(2,-1).T
    return np.vstack([[0.,0.],d[(norm(d)>5)&(norm(d)<=18)]])
def summarize(w):
    s=paths(w)
    y,loc=setpaths(w)
    off=controls()
    v=samples(s,y,loc,off)
    print('trial distances',s.r.round(2).to_list(),flush=True)
    print('exposures',len(y),'control shifts',len(off)-1,flush=True)
    rows=[]
    for (night,which),d in y.groupby(['night','selection']):
        b=v[y.expnum.isin(d.expnum)]
        c=np.clip(b,-5.,6.).mean(axis=0)
        good=np.all(np.isfinite(c),axis=0)
        if not good[0]:continue
        high=np.max(c,axis=0)
        j=high[1:]
        n=np.sum(j>=high[0])
        m=np.median(j[np.isfinite(j)])
        dz=(high[0]-m)/mad(j[np.isfinite(j)])
        print(night,which,len(b),'mean',np.round(c[:,0],2),'shifted maxima >= target',n,'of',sum(good)-1,'scale',round(dz,2))
        for i,r in enumerate(s.itertuples()):
            rows.append(dict(night=night,which=which,n=len(b),r=r.r,mean=c[i,0],exceed=n,total=sum(good)-1))
    m=(y.selection=='new')&(y.night<=58724)
    if m.any():
        a=np.clip(v[m],-5.,6.).mean(axis=0)
        print('unused August combined',m.sum(),'mean',np.round(a[:,0],3),'controls >= max',sum(a.max(axis=0)[1:]>=a.max(axis=0)[0]),flush=True)
    return pd.DataFrame(rows)
if __name__=='__main__':summarize(area/'4'/'106231_13010'/'broad')
