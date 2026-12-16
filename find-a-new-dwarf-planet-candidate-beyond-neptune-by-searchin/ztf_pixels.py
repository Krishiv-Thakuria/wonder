"""Stack calibrated ZTF images along fixed and covariant orbital predictions."""
from ztf_target import *
from sky import basis
from scipy.ndimage import map_coordinates,gaussian_filter,spline_filter


def profile(r,raw=None):
    if raw is None:raw=cut(r,r.lon,r.lat)
    with fits.open(io.BytesIO(raw)) as hd:
        h=hd[0].header
        w=WCS(h,naxis=2)
        assert abs(h['OBSJD']-r.obsjd)<1.e-5 and h['FILTER']=='ZTF_'+r.filtercode[-1]
        x=hd[0].data.astype(float)
        xy=w.all_world2pix([[r.lon,r.lat]],0)[0]
        j=w.all_world2pix([[r.lon+1/3600./np.cos(np.deg2rad(r.lat)),r.lat],[r.lon,r.lat+1/3600.]],0)-xy
        fwhm=float(h['SEEING'])
        scale=np.sqrt(abs(np.linalg.det(j)))
        assert .90<scale<1.10 and np.minimum(xy,np.array(x.shape)[::-1]-xy).min()>41
        zp=float(h['MAGZP'])
    finite=np.isfinite(x)
    sky=np.nanmedian(x)
    img=np.where(finite,x-sky,0.)
    sig=max(.65,fwhm/2.355)
    kernel=gaussian_filter(np.eye(1,31,k=15).T@np.eye(1,31,k=15),sig)
    # Smooth, locally background-subtracted matched filter. Calibrate the
    # response to the same profile. Leave detector noise in each exposure.
    def filt(z):
        return gaussian_filter(z,sig)-gaussian_filter(z,4.2)
    gain=filt(kernel)[15,15]
    y=filt(img)/gain
    y[gaussian_filter((~finite).astype(float),sig)>.04]=np.nan
    yy,xx=np.indices(x.shape)
    d=np.hypot(xx-xy[0],yy-xy[1])
    sample=y[(d>8)&(d<40)]
    loc=np.nanmedian(sample)
    noise=1.4826*np.nanmedian(abs(sample-loc))
    if not (noise>0 and np.mean(np.isfinite(sample))>.82):raise ValueError('unusable sky')
    z=np.nan_to_num((y-loc)/noise)
    coeff=spline_filter(z)
    def evaluate(offset):
        v=offset@j+xy
        return map_coordinates(coeff,np.moveaxis(v[...,::-1],-1,0),order=3,prefilter=False)
    # The flux at r=20.5 is an injection scale, not a color measurement.
    color=.78 if r.filtercode=='zg' else 0.
    sn=10**(.4*(zp-20.5-color))/noise
    info=dict(pid=r.pid,sha=hashlib.sha256(raw).hexdigest(),mjd=r.mjd,band=r.filtercode,seeing=fwhm,
            zp=zp,noise=noise,sky=sky,sigma=r.sigma,lon=r.lon,lat=r.lat,expected=sn,score=evaluate(np.zeros((1,2)))[0])
    return evaluate,info


def displacements(k,plan):
    n=len(plan)
    if k==5:return np.zeros((n,1,2))
    g=detection(k,False)
    t=plan.mjd.values
    u,du,_=g.evaluate(g.state,tdb(t),observer(t,'I41'))
    assert max(norm(u-vec(plan.lon,plan.lat))*AS)<.03
    a=AS*np.einsum('nij,njk->nik',basis(u)[:,:2],du)
    # Include a factor of two for excess PS1 scatter. Limit corrections
    # to keep every translated path inside the actual ZTF postage stamp.
    b=a@np.linalg.cholesky(g.cov)
    rng=np.random.default_rng(1783)
    d=rng.normal(size=(1800,6))
    d=np.vstack([np.zeros(6),d[:900],d[900:]*2])
    z=np.einsum('nij,kj->nki',b,d)
    return z[:,norm(z).max(axis=0)<17]


def center(z):
    c=np.median(z[1:])
    s=1.4826*np.median(abs(z[1:]-c))
    return (z-c)/s


def stack(s,weights):
    return np.einsum('ijk,i->jk',s.clip(-4.5,4.5),weights)/np.linalg.norm(weights)


def test(k,plan):
    d=displacements(k,plan)
    # Translate the full ensemble of trajectories together for each control.
    y,x=np.mgrid[-24:25:2,-24:25:2]
    sh=np.c_[x.ravel(),y.ravel()]
    sh=np.vstack([[0.,0.],sh[(norm(sh)>9)&(norm(sh)<=24)]])
    frames=[]
    records=[]
    for i,r in enumerate(plan.itertuples()):
        if (ROOT/'halt').exists():raise RuntimeError('paused')
        fun,item=profile(r)
        records.append(item)
        values=fun(sh[:,None,:]+d[i][None,:,:])
        frames.append(values)
        print(k,i,r.filtercode,round(item['score'],3),round(item['expected'],2),'sigma',round(r.sigma,2),flush=True)
    raw=np.stack(frames)
    a=pd.DataFrame(records)
    weights=np.clip(a.expected.to_numpy(),1,12)
    scores=stack(raw,weights)
    fixed=scores[:,0]
    best=np.argmax(scores[0])
    top=scores.max(axis=1)
    a['dx']=d[:,best,0]
    a['dy']=d[:,best,1]
    a['selected']=raw[:,0,best]
    result=pd.DataFrame(dict(east=sh[:,0],north=sh[:,1],fixed=fixed,best=top,npaths=d.shape[1]))
    # Estimate a selected trajectory from alternating dates and evaluate it
    # on unused nights. Each translated control repeats its own selection.
    idx=np.argsort(a.mjd)
    split=np.empty((len(sh),2))
    for j in (0,1):
        past=idx[j::2]
        other=idx[1-j::2]
        choice=np.argmax(stack(raw[past],weights[past]),axis=1)
        split[:,j]=stack(raw[other],weights[other])[np.arange(len(sh)),choice]
        result['half'+str(j)]=split[:,j]
    result['alternate']=split.mean(axis=1)
    for mag in [19.8,20.2,20.6,21.,21.4,21.8]:
        # Fixed-path injection by adding its linear matched-filter response
        # at translated positions. Background and weight maps stay fixed.
        z=raw[:,:,0:1]+a.expected.values[:,None,None]*10**(.4*(20.5-mag))
        vals=stack(z,weights)[:,0]
        result['injected'+str(mag)]=vals
    a.to_csv(folder/f'case{k}-measured.csv',index=False)
    result.to_csv(folder/f'case{k}-offsets.csv',index=False)
    return a,result


def report(k,a,r):
    print('target',k,'images',len(a),'positive',sum(a.score>0),'paths',r.npaths.iloc[0],
          'controls',len(r)-1,'median',round(a.score.median(),3),flush=True)
    for name in ['fixed','best','half0','half1','alternate']:
        v=r[name].values
        print(name,round(center(v)[0],3),'exceed',sum(v[1:]>=v[0]),flush=True)
    ref=r.fixed.values[1:]
    threshold=np.median(ref)+5.*1.4826*np.median(abs(ref-np.median(ref)))
    for name in r.filter(regex='^injected'):
        print(name,'pass',sum(r[name].values[1:]>threshold),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('cases',nargs='+',type=int)
    p.add_argument('--limit',type=int,default=18)
    p.add_argument('--pixels',action='store_true')
    p.add_argument('--freeze',action='store_true')
    opts=p.parse_args()
    for k in opts.cases:
        if opts.pixels:
            plan=pd.read_csv(folder/f'case{k}.csv').head(opts.limit)
            a,r=test(k,plan)
            if opts.freeze:
                plan.to_csv(saved/f'irsa-{k}-plan.csv',index=False)
                a.to_csv(saved/f'irsa-{k}-measured.csv',index=False)
                r.to_csv(saved/f'irsa-{k}-offsets.csv',index=False)
        else:
            a,r=[pd.read_csv(saved/f'irsa-{k}-{key}.csv') for key in ['measured','offsets']]
        report(k,a,r)
