"""Compare July 2021 DECam centroid motion and fixed pixel responses to a frozen orbit."""
from decam_g5past import *
from sky import unit
from decam_june1557 import robust
import contextlib,io
root=Path('measurements/g5-july')
suite=[1019496,1019519,1019542,1019568,1019591,1019614]

def freeze():
    root.mkdir(exist_ok=True)
    d=pd.read_csv(dest/'mosaic.csv')
    for n in d[d.mid.between(59418.,59421.)].expnum:
        path=home/f's30-{n}.fits'
        if path.exists():shutil.copyfile(path,root/path.name)
    g=pd.read_csv(home/'gaia.csv')
    g[['source_id','ra','dec','pmra','pmdec','parallax','phot_g_mean_mag','ruwe']].to_csv(root/'gaia.csv',index=False)
    ps=pd.read_csv(home/'ps1-1019262.csv')
    ps[['objID','raMean','decMean','nDetections']+[b+'MeanPSFMag'+k for b in 'gri' for k in ('','Err')]].to_csv(root/'ps1-1019262.csv',index=False)
    shutil.copyfile(home/'refjul'/'ls-dr10.fits',root/'ls-dr10.fits')

def alternative_paths(q,table):
    t=q.mid.to_numpy()
    center=table.loc[suite][['pra','pdec']].mean().to_numpy()
    p=project(table.loc[suite][['pra','pdec']].to_numpy(),center)
    c=project(q[['ra','dec']].to_numpy(),center)
    dt=(t-t.mean())*24
    design=np.c_[np.ones(len(t)),dt]
    pred=np.linalg.lstsq(design,p,rcond=None)[0]
    measured=np.linalg.lstsq(design,c,rcond=None)[0]
    print('hours',np.ptp(dt),'predicted, measured arcsec/h',pred[1],measured[1])
    print('displacement arcsec',p[-1]-p[0],c[-1]-c[0])
    print('motion, fixed RMS arcsec',np.sqrt(np.mean(norm(c-p)**2)),np.sqrt(np.mean(norm(c-c.mean(axis=0))**2)))
    # Evaluate several hypotheses on exactly the same pixels. Centroids used
    # above were constrained to small windows, so compare the flux directly.
    trial=[1.,0.,-1.,.5,1.5]
    samples=[]
    for j,r in enumerate(q.itertuples()):
        with fits.open(root/f's30-{r.expnum}.fits',memmap=False) as hd:
            a=hd[0].data.astype(float)
            w=wcs(hd[0].header)
        ok=np.isfinite(a)&(a!=0)
        valid=minimum_filter(ok.astype(int),size=33,mode='constant')>0
        im=np.where(ok,a-robust(a[ok])[0],0.)
        img,noise=field(im,r.psfsig,valid)
        xy=offsets()[None,:,:]+p[j]*np.array(trial)[:,None,None]+np.array([r.east,r.north])
        x,y=w.all_world2pix(unproject(xy.reshape(-1,2),center),0,quiet=True).T
        z=at(img,x,y)/noise
        z[at(valid.astype(float),x,y)<.999]=np.nan
        samples.append(z.reshape(len(trial),-1))
    v=np.stack(samples,axis=0)
    assert np.max(abs(v[:,0,0]-q.value.to_numpy()))<.005
    ok=np.isfinite(v).all(axis=(0,1))
    assert ok[0]
    score=np.clip(v,-5,5).sum(axis=0)/np.sqrt(len(suite))
    contrast=score[0]-score[1]
    print('path scale, clipped response',list(zip(trial,score[:,0].round(3).tolist())))
    print('walking minus stationary',round(contrast[0],3),'equal or higher',sum(ok[1:]&(contrast[1:]>=contrast[0])),'of',sum(ok[1:]))
    data=pd.DataFrame(offsets(),columns=['east','north'])
    data['valid']=ok
    for j,r in enumerate(trial):data[f'scale_{r}']=score[j]
    data['difference']=contrast
    return data

def background_check(table):
    a,h=fits.getdata(root/'ls-dr10.fits',header=True)
    z,ok,_=filtered(a[h['BANDS'].index('i')],2.35)
    x,y=WCS(h,naxis=2).all_world2pix(table.loc[suite][['pra','pdec']].to_numpy(),0).T
    assert np.all(at(ok.astype(float),x,y)>.99)
    print('DR10 i values',at(z,x,y).round(3))

def replay(save=False):
    with contextlib.redirect_stdout(io.StringIO()):
        allq,v,u=july(root)
    print('all available at freeze',len(allq))
    print(allq[['expnum','band','value','mag','miss','nearby']].round(4).to_string(index=False))
    mask=allq.expnum.isin(suite)
    q=allq[mask].copy()
    assert list(q.expnum)==suite and set(q.band)=={'i'}
    table=pd.read_csv(dest/'mosaic.csv').set_index('expnum')
    assert set(table[(table.mid.between(59419.6,59420.6))&(table.band=='i')].index)==set(suite)
    keep=np.isfinite(v[mask]).all(axis=0)&(u[mask].min(axis=0)>2.5)
    score=np.clip(v[mask],-5,5).sum(axis=0)/np.sqrt(len(suite))
    print('six i exposures',round(score[0],3),'equal or higher',sum(keep[1:]&(score[1:]>=score[0])),'of',sum(keep[1:]))
    stats=alternative_paths(q,table)
    background_check(table)
    x,r=data()
    y=augment(x,pd.read_csv(past/'measure.csv'))
    g=solve(y,r)
    uv,cv,_=g.predict(q.mid.to_numpy(),'W84')
    q['miss20']=AS*norm(vec(*uv.T)-vec(q.ra,q.dec))
    print('20-point prediction, individual arcsec',q.miss20.to_numpy().round(3))
    z=augment(y,q)
    z.loc[z.mjd>59419,'sig']=np.hypot(z.loc[z.mjd>59419,'sig'],.15)
    f=solve(z,r)
    el=elements(f.state)
    print('conditional',len(z),round(f.rms,4),round(f.chi2,3),{k:round(float(v),6) for k,v in el.items()})
    z['east'],z['north']=f.res.T
    if save:
        z.to_csv(root/'conditional.csv',index=False)
        allq.to_csv(root/'responses.csv',index=False)
        stats.to_csv(root/'motion.csv',index=False)
        pd.DataFrame([[f.epoch,*f.state]],columns=['epoch']+statecols).to_csv(root/'state.csv',index=False)
    return f
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    replay('--freeze' in sys.argv)
