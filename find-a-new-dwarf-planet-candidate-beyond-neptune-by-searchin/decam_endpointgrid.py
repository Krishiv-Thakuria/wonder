"""Search alternate apparent velocities using a second night and test on a third."""
from decam_endpointflux import *
from decam_endpoint import motion,basis,C,SYSTEM

def bank(x,step=.0045):
    # Generate states at reception time that pass through the weighted
    # mean position at emission. For each slope retain the nearest, middle
    # and farthest sampled distances consistent with a bound speed.
    t0,u,slope,err,vo=motion(x)
    b=basis(u)[:2]
    o=observer(np.array([t0]),'W84')[0]
    epoch=tdb(np.array([t0]))[0]
    vo=vo-(vo@u)*u
    h=int(3.5*err/step)
    grid=np.mgrid[-h:h+1,-h:h+1].reshape(2,-1).T*step
    d=np.geomspace(29.,260.,184)
    rho=np.sqrt(d*d-o@o+(u@o)**2)-u@o
    print('measured arcsec per hour',slope,'scale',err,'grid',len(grid),flush=True)
    out=[]
    grid=grid[norm(grid)<3.5*err]
    for i in range(0,len(grid),1100):
        m=grid[i:i+1100]+slope
        sky=m@b*24./AS
        energy=vo@vo+2.*(sky@vo)[:,None]*rho+(sky*sky).sum(axis=1)[:,None]*rho**2
        ok=energy<1.999*SYSTEM/d
        j=np.flatnonzero(ok.any(axis=1))
        if not len(j):continue
        left=ok[j].argmax(axis=1)
        right=len(d)-1-ok[j,::-1].argmax(axis=1)
        for k in [left,(left+right)//2,right]:
            v=vo+rho[k,None]*sky[j]
            pos=o+rho[k,None]*(u+v/C)
            q=pd.DataFrame(np.c_[pos,v],columns=statecols)
            q['vxsky'],q['vysky']=m[j].T
            q['r']=d[k]
            q['scale']=norm(m[j]-slope)/err
            q['epoch']=epoch
            out.append(q)
    a=pd.concat(out,ignore_index=True).drop_duplicates(['vxsky','vysky','r'])
    t=x.mjd.to_numpy()
    res=[]
    for j in range(0,len(a),2050):
        s=a.iloc[j:j+2050][statecols].to_numpy()
        y=predict(s,tdb(t)-epoch,observer(t,'W84'))[0]
        res.extend((AS*norm(y-vec(x.ra,x.dec)))**2@(x.sig.to_numpy()**-2))
    a['chi']=res
    a['delta']=a.chi-a.chi.min()
    return a[a.delta<12.25].reset_index(drop=True)

def sample(p,r,uv):
    with fits.open(p/f'{r.expnum}.fits') as hd:
        h=hd[0].header
        assert int(h['EXPNUM'])==r.expnum and hd[0].verify_checksum()==1 and h['EXTCHECK']==1
        w=WCS(h,naxis=2)
        im=hd[0].data.astype(float)
    x,y=w.all_world2pix(uv,0,quiet=True).T
    sigma=r.fwhm/.263/2.355
    good=np.isfinite(im)&(im!=0)
    z=np.where(good,im-np.median(im[good]),0.)
    smooth=gaussian_filter(z,sigma)-gaussian_filter(z,4.5*sigma)
    bg=smooth[19:-19:5,19:-19:5]
    sig=mad(bg.ravel())
    sn=(at(smooth,x,y)-np.median(bg))/sig
    inside=(x>13)&(y>13)&(x<im.shape[1]-14)&(y<im.shape[0]-14)
    return np.where(inside,sn,np.nan)

def tracks(w,nums):
    x=pd.read_csv(w/'motion.csv').iloc[:11]
    p=w/'chips'
    v=pd.read_csv(w/'pixels.csv')
    y=v[v.expnum.isin(nums)&~v.used].copy()
    assert y.expnum.is_unique and not y.expnum.isin(x.expnum).any()
    a=bank(x)
    print('states',len(a),'minimum chi',a.chi.min(),flush=True)
    epochs=y.mid.to_numpy()
    obs=observer(epochs,'W84')
    u=predict(a[statecols].to_numpy(),tdb(epochs)-a.epoch.iloc[0],obs)[0]
    for j,r in enumerate(y.itertuples()):
        cols=np.stack(lonlat(u[:,j]),axis=-1)
        a[str(r.expnum)]=sample(p,r,cols)
    ns=[]
    for date,b in y.groupby('night'):
        key='n'+str(date)
        ns.append(key)
        a[key]=a[b.expnum.astype(str).tolist()].mean(axis=1,skipna=False)
    a=a.dropna()
    print('tested',len(a),'nights',ns,'exposures',len(y))
    a['weak']=a[ns].min(axis=1)
    a['combined']=a[ns].clip(-6,7).sum(axis=1)-.28*a.delta
    fields=['r','vxsky','vysky','delta','weak']+ns
    order=['combined','weak']+ns
    if len(ns)>1:print('all above 3',sum(a.weak>3.),'all above 4',sum(a.weak>4.))
    best=[]
    for key in order:
        if key not in a or not len(a):continue
        t=a.sort_values(key,ascending=False)
        b=t.iloc[0]
        keep=np.hypot(t.vxsky-b.vxsky,t.vysky-b.vysky)>.055
        print(key, pd.concat([t.head(1),t[keep].head(1)])[fields].round(3).to_string(index=False),flush=True)
        best.append(t.head(1).assign(selected=key))
    if best:pd.concat(best).to_csv(p/'besttracks.csv',index=False)
    return a
if __name__=='__main__':
    w=area/'4'/'106231_13010'/'broad'
    nums=[891069,891070,891453,891454,891068,891452]
    tracks(w,[i for i in nums if (w/'chips'/f'{i}.fits').exists()])
