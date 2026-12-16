"""Blind moving-source searches on the independent channel 32 subfield."""
from k2_channel32 import *
from k2_dense_refine import traces,patches,select,summary
from k2_dense_future import grid_states
def dataset(n):
    keys=order()[:n]
    paths=[vis/f'{i}.npz' for i in keys]
    return paths
def area(n):return base/channel/f'blind-{n}'
def field(paths):
    return Field(paths=paths,rect=rectangle,curve=spline())
def search(n):
    d=area(n)
    d.mkdir(exist_ok=True)
    paths=dataset(n)
    assert len(paths)==n and all(p.exists() for p in paths)
    f=field(paths)
    assert len(f.t)==n
    rank=10 if n==32 else 16
    models=bank(f,1.5)
    print(channel,'begin',n,round(np.ptp(f.t),6),len(models),time.ctime(),flush=True)
    pd.DataFrame(models,columns=['rho','prograde','normal']).to_csv(d/'grid.csv',index=False)
    rows=[]
    for path in sorted(paths):
        with np.load(path,allow_pickle=False) as z:
            rows.append(dict(index=int(path.stem),tdb=float(z['tdb']),frame=str(z['filename']),
                         quality=int(z['quality']),digest=str(z['sha256'])))
    frame=pd.DataFrame(rows)
    assert np.allclose(frame.tdb,f.t,rtol=0.,atol=1.e-8)
    frame.to_csv(d/'epochs.csv',index=False)
    data,diag=prepare(f,rank)
    diag.to_csv(d/'diag.csv',index=False)
    del f.a
    gc.collect()
    for reverse in [False,True]:
        name='reverse' if reverse else 'forward'
        if (d/(name+'.csv')).exists():continue
        top,key=stack(f,data,models,reverse=reverse)
        a=peaks(top,key,models,5.5)
        print(name,len(a),[(v,int(sum(a.score>v))) for v in [6.,6.5,7.,8.]],flush=True)
        print(a.head(8).round(3).to_string(index=False),flush=True)
        a.to_csv(d/(name+'.csv'),index=False)
def refine(n):
    d=area(n)
    f=field(dataset(n))
    rows=[]
    coords=[]
    for name in ['forward','reverse']:
        z=pd.read_csv(d/(name+'.csv'))
        z['trial']=np.arange(1,len(z)+1)
        z['direction']=name
        xy,_=traces(f,z,name=='reverse')
        rows.append(z)
        coords.append(xy)
    a=pd.concat(rows,ignore_index=True)
    assert len(a)<5000
    maps,u=patches(f,np.concatenate(coords,axis=1),rank=10 if n==32 else 16)
    del f.a
    result,s,w=select(f,a,maps,u)
    for k,g in result.groupby('direction'):
        print('direction',k,flush=True)
        summary(g)
        g.to_csv(d/(k+'-refined.csv'),index=False)
        np.savez_compressed(d/(k+'-series.npz'),signal=s[:,g.index],w=w[:,g.index])
    return result
def freeze(n):
    d=area(n)
    a=pd.read_csv(d/'forward-refined.csv')
    times=pd.read_csv(d/'epochs.csv')
    f=field([sorted(dataset(n))[n//2]])
    assert abs(f.epoch-times.tdb.iat[n//2])<1.e-8
    z=grid_states(f,a,np.ptp(times.tdb.to_numpy()),number=9)
    print('frozen',z.trial.nunique(),len(a),flush=True)
    z.to_csv(d/'frozen.csv.gz',index=False)
def run(n):
    if stop():return
    search(n)
    if stop():return
    refine(n)
    freeze(n)
if __name__=='__main__':run(int(sys.argv[1]))
