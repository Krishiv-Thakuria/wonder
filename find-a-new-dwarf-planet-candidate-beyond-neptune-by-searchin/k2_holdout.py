"""Predict interleaved K2 observations without retuning any motion on the new pixels."""
from k2_predict import *
hold=packet/'hold'
box=np.s_[585:1044,416:1080]

def which():
    a=pd.read_csv(packet/'holdout.csv')
    return [root/f'{k}.npz' for k in a['index']]
def freeze():
    hold.mkdir(exist_ok=True)
    rows=[]
    manifest=set(pd.read_csv(packet/'manifest.csv')['index'])
    for path in which():
        if not path.exists():raise ValueError(path.name)
        with np.load(path,allow_pickle=False) as d:
            a={k:d[k] for k in d.files}
        assert a['index'].item() not in manifest
        a['encoded']=a['encoded'][box]
        a['origin']=[box[0].start,box[1].start]
        rows.append(dict(index=int(a['index']),frame=str(a['filename']),digest=str(a['sha256']),
                         bjd=float(a['bjd']),tdb=float(a['tdb']),quality=int(a['quality'])))
        np.savez_compressed(hold/path.name,**a)
    pd.DataFrame(rows).to_csv(hold/'manifest.csv',index=False)
    m=pd.read_csv(base/'blind-11-5'/'models.csv')
    m.head(3).to_csv(hold/'wide.csv',index=False)

def coords(f,z,curve):
    sky=positions(z,curve,f.t)
    xy=[]
    for w,u in zip(f.w,sky.transpose(1,0,2)):
        xy.append(w.all_world2pix(np.stack(lonlat(u),axis=1),0,quiet=True)-[f.x,f.y])
    return np.stack(xy)

def test(f,z,curve,npc=5,usecontrols=True):
    p,q,diag=process(f.a,npc)
    xy=coords(f,z,curve)
    score,count,signal,wt=sample(p,q,xy)
    a=pd.DataFrame(dict(trial=z.trial.to_numpy(),original=z.discovery_score.to_numpy(),
         score=score,n=count,positive=((signal>.45)&(wt>.01)).sum(axis=0)))
    if usecontrols:
        grid=np.mgrid[-8:9,-8:9].reshape(2,-1).T*4.
        grid=grid[norm(grid)>6]
        tracks=xy[:,:,None]+grid[None,None]
        val,m,_,_=sample(p,q,tracks.reshape(len(f.t),-1,2))
        val=val.reshape(len(z),-1)
        m=m.reshape(val.shape)
        good=m>=np.maximum(4,count[:,None]-2)
        a['above']=((val>=score[:,None])&good).sum(axis=1)
        a['controls']=good.sum(axis=1)
    return a,signal,wt

def replay(save=False):
    paths=[hold/f'{k}.npz' for k in pd.read_csv(hold/'manifest.csv')['index']]
    d=pd.read_csv(packet/'kepler.csv')
    curve=CubicSpline(d.tdb.to_numpy(),d[['x','y','z']].to_numpy(),extrapolate=False)
    f=Field(rect=box,paths=paths,curve=curve)
    print('usable holdout images',len(f.t),'times',f.t.round(5))
    z=pd.read_csv(packet/'hypotheses.csv')
    m=pd.read_csv(hold/'wide.csv')
    a=pd.concat([z,m],ignore_index=True)
    result,signal,w=test(f,a,curve)
    result['sample']=['patch']*len(z)+['wide']*len(m)
    print(result.round(4).to_string(index=False))
    if save:
        result.to_csv(hold/'results.csv',index=False)
        pd.DataFrame(signal).assign(tdb=f.t).to_csv(hold/'values.csv',index=False)
        pd.DataFrame(w).assign(tdb=f.t).to_csv(hold/'weights.csv',index=False)
    return result

if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    replay('--freeze' in sys.argv)
