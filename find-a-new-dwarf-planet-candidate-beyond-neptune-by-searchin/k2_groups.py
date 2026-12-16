"""Apply the fixed 32-image models to complementary K2 cadences without re-ranking motions."""
from k2_long import *

def group(which,only=None):
    plan=pd.read_csv(tag/'plan.csv')
    assert set(which)<=set('BC')
    if only is None:only=plan[plan.group.isin(list(which))]['index'].to_list()
    paths=[root/f'{k}.npz' for k in sorted(only) if (root/f'{k}.npz').exists()]
    early=set(pd.read_csv(tag/'manifest.csv')['index'])
    assert not early.intersection(only) and len(set(only))==len(only)
    return paths
def inspect(which='BC',rank=10,save=False,only=None):
    paths=group(which,only)
    assert len(paths)>=14
    f=Field(paths=paths)
    assert len(f.t)==len(paths)
    z=pd.read_csv(tag/'models.csv')
    a=pd.read_csv(tag/'remaining.csv')
    assert (z.trial==a.trial).all()
    print('visits',which,len(f.t),'span',round(np.ptp(f.t),4),flush=True)
    p,q,diag=process(f.a,rank)
    xy=coords(f,z,spline())
    score,count,signal,wt=sample(p,q,xy)
    pred=positions(z,spline(),f.t)
    b,v=forecast(f.t)
    u=np.concatenate([v[b.region=='near'],extra(f.t)[:1]])
    d=AS*norm(pred[:,None]-u[None]).min(axis=1).T/3.98
    clear=(d>=2.6)&(wt>.01)
    def combine(mask):
        w=wt*mask
        return np.sum(np.clip(signal,-5,5)*w,axis=0)/np.maximum(1.e-5,norm(w.T))
    a['score']=score;a['count']=count
    a['clear']=combine(clear);a['num']=clear.sum(axis=0)
    a['positive2']=((signal>.45)&clear).sum(axis=0)
    a['combined']=(a.untouched+a.clear)/np.sqrt(2.)
    for j,part in enumerate(np.array_split(np.arange(len(f.t)),3)):
        a['part'+str(j)]=combine(np.isin(np.arange(len(f.t)),part)[:,None]&clear)
    # Compare translated templates with the unshifted validation score.
    # These paths include the foreground crossings, as does the score column.
    ctrl=np.array([[x,y] for x in [-12.,-6.,0.,6.,12.] for y in [-12.,-6.,0.,6.,12.] if x or y])
    values=[]
    for off in ctrl:
        val,n,_,_=sample(p,q,xy+off)
        values.append(np.where(n>=count-3,val,np.nan))
    values=np.stack(values)
    a['above']=(values>=score).sum(axis=0)
    a['controls']=np.isfinite(values).sum(axis=0)
    print('controls',np.nanmedian(values),np.nanstd(values),flush=True)
    for k in (3,4,5,6):
        print('cut',k,'raw',sum(a.score>k),'clear',sum(a.clear>k),
            'shifted / path',np.sum(values>k)/len(values),flush=True)
    useful=a[(a.num>.55*len(f.t))&(a.untouched_n>=18)]
    print('after support',len(useful))
    cols1=['trial','discovery_score','untouched','score','count','clear','positive2','combined','part0','part1','part2']
    print(a.head(12)[cols1].round(3).to_string(index=False))
    print(useful.nlargest(10,'combined')[cols1].round(3).to_string(index=False),flush=True)
    if save:
        out=wide/f'group-{which}-{len(f.t)}-{rank}'
        out.mkdir(exist_ok=True)
        a.to_csv(out/'audit.csv',index=False)
        pd.DataFrame(dict(index=[int(k.stem) for k in paths],tdb=f.t)).to_csv(out/'visits.csv',index=False)
        np.savez_compressed(out/'values.npz',signal=signal,wt=wt,controls=values)
    return a
if __name__=='__main__':inspect(sys.argv[1],int(sys.argv[2]),True)
