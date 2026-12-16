"""Use a common range for all four earlier data sets and make C9a forecasts."""
from k2_dense_previous import *
from k2_firsthalf import choices
from sky import elements
from pathlib import Path
archive95=tag/'dense'
def rank(data,meta,z,save=False,folder=deep):
    count=65
    assert np.all(z.path.to_numpy().reshape(-1,count)==np.arange(count))
    series=np.stack(data)
    raw=series.sum(axis=0)
    good=(series[:,:,:,2]>=7).all(axis=0)&(raw[:,:,2]>=42)
    score=np.where(good,raw[:,:,0]/np.maximum(np.sqrt(raw[:,:,1]),1.e-6),-np.inf)
    score=score.reshape(len(raw),-1,count)
    best=score.max(axis=2)
    index=score[0].argmax(axis=1)
    col=np.arange(len(index))*count+index
    d=meta.set_index('trial').loc[z.trial.to_numpy()[::count]].reset_index()
    d['path']=index
    d['model']=col
    d['range']=z.rho.to_numpy()[col]
    d['earlier']=best[0]
    d['support']=raw[0,col,2].astype(int)
    d['above']=((best[1:]>=best[:1])&np.isfinite(best[1:])).sum(axis=0)
    d['controls']=np.isfinite(best[1:]).sum(axis=0)
    for label,v in zip('EFGH',series):
        d[label]=v[0,col,0]/np.maximum(np.sqrt(v[0,col,1]),1.e-6)
    d['min_early']=d[list('EFGH')].min(axis=1)
    d['combined']=(d.score*np.sqrt(95.)+np.sqrt(78.)*d.earlier)/np.sqrt(173.)
    d['min_group']=np.minimum(d.min_early,d.weakest)
    valid=np.isfinite(d.earlier)
    print('common path',sum(valid),'of',len(d),'control coverage',np.isfinite(best[1:]).sum()/20,flush=True)
    for v in [2.5,3.,3.5,4.,4.5,5.]:
        print(v,int(sum(best[0]>v)),(best[1:]>v).sum()/20,flush=True)
    show=['trial','score','trimmed','weakest','range','earlier','E','F','G','H','combined']
    print(d[valid].nlargest(14,'combined')[show].round(2).to_string(index=False))
    print('positive in eight groups',sum(valid&(d.min_group>0.)),flush=True)
    print(d[valid&(d.min_group>0.)].nlargest(8,'earlier')[show].round(2).to_string(index=False),flush=True)
    if save:
        d.to_csv(folder/'common.csv',index=False)
        np.savez_compressed(folder/'common-control.npz',best=best,trial=d.trial.to_numpy())
        # Store all unshifted component scores so the common-range selection is reproducible.
        np.savez_compressed(folder/'components.npz',series=series[:,0],trial=z.trial.to_numpy(),
                           rho=z.rho.to_numpy(),path=z.path.to_numpy())
    return d
def integrate(save=False):
    values=[]
    for label in 'EFGH':
        with np.load(deep/(label+'-previous.npz'),allow_pickle=False) as a:
            values.append(a['values'])
    z=pd.read_csv(deep/'range-grid.csv.gz')
    meta=pd.read_csv(deep/'forward-refined.csv')
    d=rank(values,meta,z,save)
    if not save:return d
    eligible=d[np.isfinite(d.combined)]
    picks=eligible.nlargest(25,'combined')
    selected=z.iloc[picks.model.to_numpy()].copy()
    states=selected[cols].to_numpy()
    for key in ['q','inc','r','a','e']:
        selected[key]=[elements(p)[key] for p in states]
    selected['rank']=np.arange(1,len(selected)+1)
    selected.to_csv(deep/'c9a-models.csv',index=False)
    pd.DataFrame(dict(index=choices(),batch=np.repeat(['I','J'],27))).to_csv(deep/'c9a-plan.csv',index=False)
    t=np.arange(57501.,57526.21,.1)
    u=positions(selected,spline(),t)
    pred=[]
    for j,r in enumerate(selected.itertuples()):
        ra,dec=lonlat(u[j])
        pred.append(pd.DataFrame(dict(trial=r.trial,tdb=t,ra=ra,dec=dec)))
    pd.concat(pred,ignore_index=True).to_csv(deep/'c9a-sky.csv.gz',index=False)
    return d
def replay(folder=archive95):
    d=pd.read_csv(folder/'common.csv')
    with np.load(folder/'components.npz',allow_pickle=False) as a:
        m=a['series']
        v=m.sum(axis=0)
        good=(m[:,:,2]>=7).all(axis=0)&(v[:,2]>=42)
        score=np.where(good,v[:,0]/np.maximum(np.sqrt(v[:,1]),1.e-6),-np.inf).reshape(-1,65)
        assert np.array_equal(d.path,score.argmax(axis=1))
        assert np.allclose(d.earlier,score.max(axis=1))
        assert np.allclose(d['range'],a['rho'][d.model])
    with np.load(folder/'common-control.npz',allow_pickle=False) as a:
        b=a['best']
        assert np.allclose(d.earlier,b[0])
        assert np.array_equal(d.above,((b[1:]>=b[:1])&np.isfinite(b[1:])).sum(axis=0))
        print('covered',np.isfinite(b[0]).sum(),'controls',np.isfinite(b[1:]).sum()/20)
        for v in [2.5,3.,3.5,4.,4.5,5.]:
            print(v,int(sum(b[0]>v)),(b[1:]>v).sum()/20)
    print(d.nlargest(10,'combined')[['trial','score','earlier','combined','range']].round(3).to_string(index=False))
if __name__=='__main__':
    if '--generate' in sys.argv:integrate(True)
    else:replay()
