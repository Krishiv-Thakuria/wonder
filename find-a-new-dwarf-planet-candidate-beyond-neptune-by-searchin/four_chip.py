"""Freeze the local sky, matched filters and real noise for the unused image test."""
from four_pixels import outer,saved,pd,np,norm,argparse,site,fit,AS,vec
from decam_measure import measure
from types import SimpleNamespace

def prepare(exp,w=None,tag=''):
    if w is None:w=outer/'pixel-005-0'
    v=pd.read_csv(w/f'pixel-{exp}.csv').iloc[0]
    u=pd.read_csv(w/'plan.csv')
    y=u[u.expnum==exp].iloc[0]
    q=SimpleNamespace(**dict(v,exposure=y.exptime))
    fr=measure(q,return_frame=True,filename=w/(v.id+'.target.fits'))
    grid=np.mgrid[-10:11,-10:11].reshape(2,-1).T*.12
    grid=grid[norm(grid)<=1.201]
    k=np.stack([fr.filter(fr.raw(x)) for x in grid])
    controls=np.mgrid[-4:5,-4:5].reshape(2,-1).T*5.
    controls=controls[norm(controls)>1.]
    pixels=np.rint(fr.pix(controls)).astype(int)
    noisy=np.stack([fr.cut(i,j) for i,j in pixels])
    np.savez_compressed(saved/f'y4-{exp}{tag}.npz',grid=grid,k=k,center=fr.stamp,noise=noisy,sky=fr.sky,
                      dx=controls,info=np.array([v.mjd,v.pred_ra,v.pred_dec,v.sigmax,v.sn,y.depth10sig,y.depth95]))
def replay(exp,orbit=None,tag=''):
    with np.load(saved/f'y4-{exp}{tag}.npz') as data:
        grid,k,stamp,noise,sky,dx,v=(data[a] for a in ('grid','k','center','noise','sky','dx','info'))
    t,ra,dec,sigma,sn,lim,depth=v
    if orbit is not None:d,g=orbit
    else:
        d=pd.read_csv(saved/'y4-inputs.csv')
        d=d[d.ref=='005-0'].sort_values('mjd')
        a=pd.read_csv(saved/'y4-paths.csv')
        g=fit(d,a[a.ref=='005-0'].iloc[0])
    pos,c,_=g.predict([t],site)
    err=AS*norm(vec(*pos[0])-vec(ra,dec))
    assert err<.003
    unit=k/norm(k)[:,None]
    central=np.argmin(norm(grid))
    response=unit@stamp/sky
    assert abs(response[central]-sn)<.001
    print('exposure',exp,'mjd',t,'ephemeris difference',err,'arcsec','major sigma',sigma)
    print('position',ra,dec,'center',sn,'grid maximum',response.max(),'grid size',len(grid))
    if 'mag' in d:print('r range',d.loc[d['filter']=='r','mag'].agg(['min','max']).to_list())
    else:print('V proxy range',d.V.agg(['min','max']).to_list())
    print('10sigma and 95% survey depths',lim,depth)
    # Test a deliberately weak 12-sigma source on the actual sky backgrounds.
    # This estimates sensitivity to the filter shape, without a flux zero point.
    rng=np.random.default_rng(591490)
    idx=rng.choice(np.flatnonzero(norm(grid)<.88),len(noise))
    before=noise@unit.T/sky
    after=(noise+12*sky*unit[idx])@unit.T/sky
    print('controls',len(dx),'max >= 5',sum(before.max(axis=1)>=5),'planted >= 5',sum(after.max(axis=1)>=5),
          'planted near truth',sum((after.max(axis=1)>=5)&(norm(grid[idx]-grid[after.argmax(axis=1)])<.4)))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('exp',type=int,nargs='?',default=591490)
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:prepare(a.exp)
    replay(a.exp)
