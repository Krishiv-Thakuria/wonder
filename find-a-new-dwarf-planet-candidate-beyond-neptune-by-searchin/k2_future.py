"""Sky-plane extrapolation after the first 36 images. Test on seven later cadences."""
from k2_curve import *
def forecast(t):
    b=pd.read_csv(arc/'profiles.csv')
    u,_,_=propagate(b[cols].to_numpy(),b.epoch.to_numpy(),t,spline()(t))
    return b,u
def freeze_predictions():
    t=np.arange(57568.1,57569.51,.01)
    b,u=forecast(t)
    rows=[]
    for row,a in zip(b.itertuples(),u):
        ra,dec=lonlat(a)
        rows.append(pd.DataFrame(dict(trial=row.trial,model=row.region,tdb=t,ra=ra,dec=dec)))
    pd.concat(rows,ignore_index=True).to_csv(arc/'future.csv',index=False)
    pd.DataFrame(dict(index=keys()[25:32])).to_csv(arc/'holdout.csv',index=False)
def check(save=False):
    keys2=pd.read_csv(arc/'holdout.csv')['index']
    paths=[root/f'{k}.npz' for k in keys2]
    f=Field(paths=paths,rect=np.s_[520:984,485:1112])
    assert len(f.t)==7 and f.t.min()>pd.read_csv(arc/'times.csv').tdb.max()
    b,u=forecast(f.t)
    p,q,diag=process(f.a,3)
    xy=np.stack([w.all_world2pix(np.stack(lonlat(v),axis=1),0,quiet=True)-[f.x,f.y]
        for w,v in zip(f.w,u.transpose(1,0,2))])
    score,count,signal,wt=sample(p,q,xy)
    print('detector xy start/end')
    print((xy[[0,-1]]+[f.x,f.y]).round(1))
    print(b[['trial','region']].assign(score=score,n=count))
    rows=[]
    for j,r in enumerate(b.itertuples()):
        a,d=lonlat(u[j])
        rows.append(pd.DataFrame(dict(index=keys2,trial=r.trial,model=r.region,tdb=f.t,ra=a,dec=d,
             x=xy[:,j,0]+f.x,y=xy[:,j,1]+f.y,response=signal[:,j],weight=wt[:,j])))
    result=pd.concat(rows,ignore_index=True)
    if save:result.to_csv(arc/'check.csv',index=False)
    return result
if __name__=='__main__':
    if '--plan' in sys.argv:freeze_predictions()
    else:check('--save' in sys.argv)
