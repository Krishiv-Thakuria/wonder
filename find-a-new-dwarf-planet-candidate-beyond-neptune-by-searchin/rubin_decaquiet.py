"""Separate alerts that repeat at the same fixed sky position on other nights."""
from rubin_decadrift import *

def audit(d,x):
    u=vec(d.ra,d.dec)
    tree=cKDTree(u)
    t=d.utc.to_numpy()
    result=[]
    for j in range(0,len(x),22000):
        if stop():raise SystemExit
        y=x.iloc[j:j+22000]
        a=y.index.to_numpy()
        np.testing.assert_array_equal(d.measurement_id.iloc[a].to_numpy(),y.measurement_id)
        # Count distinct nearby visits, ignoring the alert itself.
        lists=tree.query_ball_point(u[a],.73/AS)
        count=np.array(list(map(len,lists)))
        i=np.repeat(np.arange(len(a)),count)
        k=np.concatenate(lists).astype(int)
        dt=abs(t[a[i]]-t[k])
        other=np.bincount(i[dt>1.25],minlength=len(a))
        prior=np.bincount(i[dt>30],minlength=len(a))
        dist=AS*norm(u[k]-u[a[i]])
        close=np.bincount(i[(dt>1.25)&(dist<.35)],minlength=len(a))
        result.append(pd.DataFrame(dict(key=a,near=other,far=prior,same=close)))
    z=pd.concat(result,ignore_index=True).set_index('key')
    return z

def subset(x,q):
    n=q[['i','j']].to_numpy()
    data=x.loc[n.ravel()].reset_index(drop=True)
    def take(key):return data[key].to_numpy().reshape(-1,2)
    q=q.copy()
    q['repeat']=np.sum(take('same'),axis=1)
    q['other']=np.sum(take('near'),axis=1)
    q['sn']=np.min(take('snr'),axis=1)
    q['rel']=np.min(np.nan_to_num(take('reliability'),nan=.50),axis=1)
    q['score']=np.log1p(q.sig)+np.log1p(q.span)+q.rel*1.2-.46*q.dV-.25*np.maximum(0,q.speederr)-.40*np.log1p(q.other)
    return q
def run():
    d=read()
    x=pd.read_csv(out/'exposures.csv.gz').set_index('key')
    print('exposures',len(x),flush=True)
    z=audit(d,x)
    print('same',sum(z.same>0),'within 0.73',sum(z.near>0),flush=True)
    z.to_csv(out/'repeats.csv.gz')
    x=x.join(z)
    for _ in range(120):
        if stop():return
        if (out/'pairs.csv.gz').exists():
            try:
                with gzip.open(out/'pairs.csv.gz') as f:
                    while f.read(4*1024*1024):pass
                break
            except EOFError:pass
        time.sleep(12)
    else:raise IOError('pair table unavailable')
    y=pd.read_csv(out/'pairs.csv.gz')
    print('pairs',len(y),flush=True)
    q=subset(x,y[(y.sig>3.)&(y.span>.18)])
    q=q[(q['repeat']==0)&(q.sn>5.1)&(q.rel>.20)].sort_values('score',ascending=False)
    q.to_csv(out/'quiet.csv.gz',index=False)
    print('quiet',len(q),flush=True)
    for sn,rel in [(3,.2),(4,.4),(5,.5),(6,.7),(8,.8)]:
        y=q[(q.sig>sn)&(q.rel>=rel)]
        print(sn,rel,len(y),len(y[y.other==0]),'coords',y.ra.round().value_counts().head(4).to_dict())
if __name__=='__main__':run()
