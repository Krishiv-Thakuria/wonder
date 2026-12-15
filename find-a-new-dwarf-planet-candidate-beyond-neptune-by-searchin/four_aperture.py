"""Test the strong background gradient at exposure 491003 with nested fitting regions."""
from four_chip import *
from four_warps import inputs
def capture():
    w,d,r=inputs('15850-018-2302')
    w=w/r.ref
    v=pd.read_csv(w/'pixel-491003.csv').iloc[0]
    q=SimpleNamespace(**dict(v,exposure=90.))
    fr=measure(q,return_frame=True,filename=w/(v.id+'.target.fits'))
    with np.load(saved/'y4-491003.npz') as f:
        np.testing.assert_allclose(f['center'],fr.stamp)
        delta=f['grid']
    kernel=np.stack([fr.raw(x) for x in delta])
    bright=fr.d[fr.d.sn>10].copy()
    bright['distance']=norm(bright[['east','north']].values)
    near=bright.nsmallest(2,'distance')
    xy=near[['x','y']].values-[fr.x,fr.y]
    np.savez_compressed(saved/'deep-491003-mask.npz',uv=fr.uv,psf=kernel,bright=xy)
def run():
    with np.load(saved/'y4-491003.npz') as f:
        grid,old,center,noise,sigma=(f[k] for k in ['grid','k','center','noise','sky'])
    with np.load(saved/'deep-491003-mask.npz') as f:
        uv,psf,star=(f[k] for k in ['uv','psf','bright'])
    axis=np.argmin(norm(grid))
    small=norm(grid)<.45
    print('peaks relative to prediction in pixels',star)
    xy=np.column_stack([np.ones(len(uv)),uv])
    for r in [30.,10.,9.,8.,7.,6.,5.]:
        use=norm(uv)<r
        q=np.linalg.qr(xy[use])[0]
        p=psf[:,use]
        k=p-(p@q)@q.T
        if r==30:np.testing.assert_allclose(k,old,atol=1.e-8)
        filt=k/norm(k)[:,None]
        sn=filt@center[use]/sigma
        # Fixed flux across all apertures. Preserve real noise and the full
        # original gradient in the central injection test.
        amp=12*sigma/norm(old[axis])
        fake=sn[None,:]+amp*(p[small]@filt.T)/sigma
        cand=np.argmax(fake[:,small],axis=1)
        controls=noise[:,use]@filt[small].T/sigma
        print('radius',r,'pixels',sum(use),'sn',sn[axis].round(3),'peak',sn[small].max().round(3),
              'sky',sum(controls.max(axis=1)>5),'of',len(controls),'injected positions',sum(small),
              'pass',sum(fake[:,small].max(axis=1)>5),'near',sum(norm(grid[small][cand]-grid[small])<.4))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:capture()
    run()
