"""Predict earlier K2 positions from the 95-frame search. Do not adjust paths to the earlier images."""
from k2_dense_refine import *
from k2_reserved import inputs
def angular(f,z,span):
    _,state=traces(f,z)
    trial=pd.DataFrame(state,columns=cols)
    trial['epoch']=f.epoch-z.rho.to_numpy()/C
    # Express the four fitted detector corrections in the reference WCS.
    params=z[['dx','dy','sx','sy']].to_numpy()
    times=np.array([-.025,0.,.025])
    pred=positions(trial,spline(),f.epoch+times)
    u=[]
    for j,dt in enumerate(times):
        rd=np.stack(lonlat(pred[:,j]),axis=1)
        a=f.ref.all_world2pix(rd,0,quiet=True)
        a+=params[:,:2]+2.*dt/span*params[:,2:]
        u.append(vec(*f.ref.all_pix2world(a,0).T))
    return u[1],(u[2]-u[0])/.05

def grid_states(f,d,span,number=9):
    t=f.epoch
    u,rate=angular(f,d,span)
    obs,vo=f.obs[f.id],f.vel
    rho=np.geomspace(25.,400.,1601)
    pos=obs+u[:,None]*rho[None,:,None]
    dr=-dot(u,vo)
    v=(vo+rho[None,:,None]*rate[:,None]+dr[:,None,None]*u[:,None])/(1.-dr[:,None,None]/C)
    bound=norm(v)**2*norm(pos)<2.*SYSTEM
    rows=[]
    for j,k in enumerate(d.trial):
        where=np.flatnonzero(bound[j])
        if not len(where):continue
        ix=where[np.rint(np.linspace(0,len(where)-1,number)).astype(int)]
        m=pd.DataFrame(np.c_[pos[j,ix],v[j,ix]],columns=cols)
        m['epoch']=t-rho[ix]/C
        m['rho']=rho[ix]
        m['trial']=k
        m['path']=np.arange(number)
        rows.append(m)
    return pd.concat(rows,ignore_index=True)
def create():
    z=pd.read_csv(deep/'forward-refined.csv')
    times=pd.read_csv(deep/'epochs.csv')
    f=Field(paths=[visits()[len(times)//2]],curve=spline())
    assert abs(f.epoch-times.tdb.iat[len(times)//2])<1.e-9
    states=grid_states(f,z,np.ptp(times.tdb.to_numpy()))
    print('predictions',len(states),'for',states.trial.nunique(),'of',len(z),flush=True)
    states.to_csv(deep/'frozen.csv.gz',index=False)
    return states
def observe(label,z):
    f=Field(paths=inputs(label),curve=spline())
    assert len(f.t)==18
    p,q,d=process(f.a,7)
    xy=coords(f,z,spline())
    signal=[];weight=[]
    shifts=np.mgrid[-2:3,-2:3].reshape(2,-1).T*9.
    for shift in shifts:
        if stop():raise SystemExit
        _,_,v,w=sample(p,q,xy+shift)
        signal.append(v)
        weight.append(w)
    print(label,round(f.t.min(),4),round(f.t.max(),4),time.ctime(),flush=True)
    np.savez_compressed(deep/f'check-{label}.npz',offsets=shifts,signal=np.stack(signal),
                        weight=np.stack(weight),t=f.t,xy=xy)
def assess(labels='EF',save=False):
    z=pd.read_csv(deep/'frozen.csv.gz')
    ranking=pd.read_csv(deep/'forward-refined.csv')
    assert np.all(z.path.to_numpy().reshape(-1,9)==np.arange(9))
    values=[];weights=[]
    for label in labels:
        with np.load(deep/f'check-{label}.npz',allow_pickle=False) as d:
            assert np.all(d['offsets'][12]==0.)
            values.append(d['signal'])
            weights.append(d['weight'])
    def part(v,w):
        return (np.clip(v,-4.5,4.5)*w).sum(axis=1)/np.maximum(np.sqrt((w*w).sum(axis=1)),1.e-7)
    v=np.concatenate(values,axis=1);w=np.concatenate(weights,axis=1)
    s=part(v,w)
    count=(w>.01).sum(axis=1)
    ok=count>=int(np.ceil(len(labels)*9.))
    for q in weights:ok&=(q>.01).sum(axis=1)>=7
    trial=z.trial.to_numpy()[::9]
    d=ranking.set_index('trial').loc[trial].copy()
    val=np.where(ok,s,-np.inf).reshape(25,-1,9)
    best=val.max(axis=2)
    path=val[12].argmax(axis=1)
    col=9*np.arange(len(path))+path
    d['path']=path
    d['pred_range']=z.rho.to_numpy()[col]
    d['validation']=best[12]
    d['n']=count[12,col]
    d['other_positive']=((v[12]>.45)&(w[12]>.01)).sum(axis=0)[col]
    for label,a,b in zip(labels,values,weights):
        d['score_'+label]=part(a,b)[12,col]
    d['combined']=(d.score*np.sqrt(95)+d.validation*np.sqrt(len(labels)*18))/np.sqrt(95+len(labels)*18)
    d['controls']=np.isfinite(best).sum(axis=0)-np.isfinite(best[12])
    d['above']=np.sum(best>=best[12],axis=0)-1
    d=d.reset_index()
    valid=np.isfinite(d.validation)
    repeat=(d.weakest>1.)&(d.trimmed>3.4)
    print('groups',labels,'valid',valid.sum(),'repeat',sum(repeat&valid),flush=True)
    for cut in [2.5,3.,3.5,4.,4.5]:
        other=np.delete(best,12,axis=0)
        matched=other[:,repeat]
        print(cut,int(sum(best[12]>cut)),round(float((other>cut).sum()/24.),2),
              'repeat',int(sum(best[12,repeat]>cut)),round(float((matched>cut).sum()/24.),2),flush=True)
    show=['trial','score','trimmed','weakest','pred_range','validation','n','other_positive']+['score_'+l for l in labels]+['above','controls','combined']
    print('best combined',flush=True)
    print(d[valid].nlargest(15,'combined')[show].round(2).to_string(index=False),flush=True)
    print('repeated',flush=True)
    print(d[repeat&valid].nlargest(9,'validation')[show].round(2).to_string(index=False),flush=True)
    if save:
        d.to_csv(deep/f'recheck-{labels}.csv',index=False)
        np.savez_compressed(deep/f'controls-{labels}.npz',trial=trial,score=best)
    return d
if __name__=='__main__':
    if '--freeze' in sys.argv:
        z=create()
        for label in 'EF':observe(label,z)
    assess(save='--save' in sys.argv)
