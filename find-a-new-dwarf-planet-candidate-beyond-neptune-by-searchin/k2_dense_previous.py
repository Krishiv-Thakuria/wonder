"""A second independent test of the 95-frame peaks over a longer time baseline."""
from k2_dense_future import *
from k2_na6test import paths_for
def make_model(count):
    d=pd.read_csv(deep/'forward-refined.csv')
    times=pd.read_csv(deep/'epochs.csv')
    f=Field(paths=[visits()[len(times)//2]],curve=spline())
    z=grid_states(f,d,np.ptp(times.tdb.to_numpy()),count)
    return z

def search_block(group,z):
    f=Field(paths=paths_for(group),curve=spline())
    assert len(f.t)==(21 if group in 'GH' else 18)
    p,q,_=process(f.a,7)
    del f.a
    # Translations transverse to the predicted range of motion help avoid
    # counting different ranges on the same track as independent controls.
    shift=np.array([[0.,0.]]+[[x,y] for x in [-24.,-12.,0.,12.,24.] for y in [-18.,-9.,9.,18.]])
    vals=np.empty((len(shift),len(z),3),dtype='f4')
    for i in range(0,len(z),2450):
        if stop():raise SystemExit
        part=z.iloc[i:i+2450]
        xy=coords(f,part,spline())
        for j,off in enumerate(shift):
            s,n,v,w=sample(p,q,xy+off)
            vals[j,i:i+len(s),0]=np.sum(np.clip(v,-4.5,4.5)*w,axis=0)
            vals[j,i:i+len(s),1]=np.sum(w*w,axis=0)
            vals[j,i:i+len(s),2]=n
        if i%9800==0:print(group,i,len(z),time.ctime(),flush=True)
    np.savez_compressed(deep/(group+'-previous.npz'),values=vals,offset=shift,tdb=f.t)
def trialcount(count=65):
    z=make_model(count)
    z.to_csv(deep/'range-grid.csv.gz',index=False)
    for g in 'GH':search_block(g,z)
def compare_earlier(folder=deep,save=False):
    z=pd.read_csv(folder/'range-grid.csv.gz')
    r=pd.read_csv(folder/'recheck-EF.csv').set_index('trial')
    v=[]
    for k in 'GH':
        with np.load(folder/(k+'-previous.npz')) as a:v.append(a['values'])
    m=np.sum(v,axis=0)
    good=(v[0][:,:,2]>=8)&(v[1][:,:,2]>=8)&(m[:,:,2]>=21)
    s=m[:,:,0]/np.maximum(np.sqrt(m[:,:,1]),1.e-6)
    count=z.path.max()+1
    assert np.all(z.path.to_numpy().reshape(-1,count)==np.arange(count))
    ids=z.trial.to_numpy()[::count]
    score=np.where(good,s,-np.inf).reshape(len(m),-1,count)
    best=score.max(axis=2)
    choice=score[0].argmax(axis=1)
    col=choice+np.arange(len(ids))*count
    d=r.loc[ids].copy()
    d['G_H']=best[0]
    d['range_GH']=z.rho.to_numpy()[col]
    d['n_GH']=m[0,col,2]
    d['ncontrol_GH']=np.isfinite(best[1:]).sum(axis=0)
    d['above_GH']=(best[1:]>=best[:1]).sum(axis=0)
    for group,arr in zip('GH',v):
        d['score_'+group]=arr[0,col,0]/np.maximum(np.sqrt(arr[0,col,1]),1.e-6)
    d['total']=(d.score*np.sqrt(95.)+d.validation*6.+d.G_H*np.sqrt(42.))/np.sqrt(173.)
    d=d.reset_index()
    valid=np.isfinite(best[0])
    print('covered',valid.sum(),'of',len(d),flush=True)
    for level in [2.5,3.,3.5,4.,4.5,5.]:
        print(level,(best[0]>level).sum(),round((best[1:]>level).sum()/(len(m)-1),2),flush=True)
    show=['trial','score','trimmed','validation','pred_range','G_H','range_GH','score_G','score_H','n_GH','total']
    print(d[valid].nlargest(12,'total')[show].round(2).to_string(index=False))
    print('highest on the earlier interval')
    print(d[valid].nlargest(6,'G_H')[show].round(2).to_string(index=False),flush=True)
    if save:d.to_csv(folder/'recheck-GH.csv',index=False)
    return d
if __name__=='__main__':
    if '--reduce' in sys.argv:trialcount()
    compare_earlier(save='--save' in sys.argv)
