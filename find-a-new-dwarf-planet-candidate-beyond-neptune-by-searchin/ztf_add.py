"""Inject a single seeing-dependent star at a time on translated orbital predictions."""
from ztf_pixels import *


def insert(row,shifts,levels):
    raw=cut(row,row.lon,row.lat)
    with fits.open(io.BytesIO(raw)) as hd:
        a=hd[0].data.astype(float)
        h=hd[0].header
        w=WCS(h,naxis=2)
        fwhm=float(h['SEEING'])
        zp=float(h['MAGZP'])
    ra=row.lon+shifts[:,0]/3600./np.cos(np.deg2rad(row.lat))
    dec=row.lat+shifts[:,1]/3600.
    xy=w.all_world2pix(np.stack([ra,dec],axis=1),0)
    sig=max(.65,fwhm/2.355)
    yy,xx=np.indices(a.shape)
    med=np.nanmedian(a)
    clean=np.nan_to_num(a-med)
    kernel=np.zeros((31,31))
    kernel[15,15]=1.
    kernel=gaussian_filter(kernel,sig)
    def filt(x):
        return gaussian_filter(x,sig)-gaussian_filter(x,4.2)
    gain=filt(kernel)[15,15]
    mask=gaussian_filter((~np.isfinite(a)).astype(float),sig)>.04
    beta=2.7
    width=fwhm/(2*np.sqrt(2**(1/beta)-1))
    scores=[]
    for x,y in xy:
        r2=(xx-x)**2+(yy-y)**2
        # Moffat wings and subpixel centering. Keep the actual field's
        # noise, recompute location and scatter for each modified image.
        model=(1.+r2/width**2)**(-beta)
        model/=model.sum()
        ring=(r2>64)&(r2<40**2)&(~mask)
        z=[]
        for mag in levels:
            color=.78 if row.filtercode=='zg' else 0.
            amp=10**(.4*(zp-mag-color)) if mag else 0.
            v=filt(clean+amp*model)/gain
            loc=np.median(v[ring])
            std=1.4826*np.median(abs(v[ring]-loc))
            v=(v-loc)/std
            v[mask]=0.
            z.append(map_coordinates(v,[[y],[x]],order=3)[0])
        scores.append(z)
    return np.array(scores)


def measure(k):
    d=pd.read_csv(saved/f'irsa-{k}-plan.csv')
    support=pd.read_csv(saved/f'irsa-{k}-measured.csv')
    r=pd.read_csv(saved/f'irsa-{k}-offsets.csv')
    assert (d.pid==support.pid).all()
    rng=np.random.default_rng(538)
    sh=r[['east','north']].values[rng.choice(np.arange(1,len(r)),size=36,replace=False)]
    mags=[0.,20.5,21.5,22.,22.5,23.]
    values=[]
    for i,x in enumerate(d.itertuples()):
        if (ROOT/'halt').exists():return
        assert hashlib.sha256(cut(x,x.lon,x.lat)).hexdigest()==support.sha.iloc[i]
        values.append(insert(x,sh,mags))
    z=stack(np.stack(values),np.clip(support.expected.to_numpy(),1.,12.))
    ref=r.fixed.values[1:]
    med=np.median(ref)
    sn=(z-med)/(1.4826*np.median(abs(ref-med)))
    q=pd.DataFrame(dict(east=np.repeat(sh[:,0],len(mags)),north=np.repeat(sh[:,1],len(mags)),
        mag=np.tile(mags,len(sh)),score=sn.ravel()))
    q.to_csv(saved/f'irsa-{k}-added.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('cases',type=int,nargs='+')
    p.add_argument('--pixels',action='store_true')
    args=p.parse_args()
    for k in args.cases:
        if args.pixels:measure(k)
        a=pd.read_csv(saved/f'irsa-{k}-added.csv')
        assert len(a)==216
        a['found']=a.score>5.
        print(k,a.groupby('mag').agg(n=('score','size'),hits=('found','sum'),median=('score','median')).round(3).to_string(),flush=True)
