"""Separate full-length tracks from crossings by foreground movers."""
from k2_future import *
wide=base/'blind-32-10'

def models(w=wide):
    z=pd.read_csv(w/'models.csv')
    t=pd.read_csv(w/'times.csv').tdb.to_numpy()
    d=np.load(w/'values.npz',allow_pickle=False)
    assert d['signals'].shape==d['wgt'].shape==(len(t),len(z))
    assert len(t)==32
    return z,t,d['signals'],d['wgt']

def overlap(z,t,signal,wt,supplement=None):
    b,u=forecast(t)
    near=u[b.region=='near']
    if supplement is not None:near=np.concatenate([near,supplement])
    sky=positions(z,spline(),t)
    gap=AS*norm(near[:,None,:,:]-sky[None,:,:,:])/3.98
    d=gap.min(axis=0).T
    val=np.clip(signal,-5.,5.)
    valid=wt>.01
    def score(use):
        k=wt*use
        return (val*k).sum(axis=0)/np.maximum(.00001,norm(k.T))
    total=score(valid)
    assert np.max(abs(total-z.check.to_numpy()))<.001
    a=z[['trial','anchor_x','anchor_y','discovery_score','check','valid','positive']].copy()
    a['near']=np.argmin(gap.min(axis=2),axis=0)+1
    a['sep']=d.min(axis=0)
    a['affected']=((d<2.6)&valid).sum(axis=0)
    a['untouched']=score((d>=2.6)&valid)
    a['untouched_n']=((d>=2.6)&valid).sum(axis=0)
    for j,part in enumerate(np.array_split(np.arange(len(t)),4)):
        a['s'+str(j)]=score(np.isin(np.arange(len(t)),part)[:,None]&valid)
    return a
def summary(w=wide):
    z,t,signal,wt=models(w)
    a=overlap(z,t,signal,wt)
    print('trials',len(a),'affected',sum(a.affected>0),'multiple affected',sum(a.affected>=3))
    print(a.head(12).round(2).to_string(index=False))
    print('all quarters >1.7',sum(a[['s0','s1','s2','s3']].min(axis=1)>1.7))
    print(a[a.affected==0].nlargest(8,'check').round(2).to_string(index=False))
    return a
if __name__=='__main__':summary().to_csv(wide/'overlap.csv',index=False)
