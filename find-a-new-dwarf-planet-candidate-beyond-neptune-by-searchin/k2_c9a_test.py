"""Blind scores in each of the two independent C9a groups for 25 frozen C9b paths."""
from k2_dense_joint import *
from k2_firsthalf import left
from k2_na6test import fixed_path
def models():
    a=pd.read_csv(archive95/'c9a-models.csv')
    z=fixed_path().assign(trial=0)
    return pd.concat([a,z],ignore_index=True)
# No RA_OBJ or DEC_OBJ in C9b index 1242 (QUALITY=32800).
gaps={'K':{1242},'M':set()}
def names(group):
    if group in ('K','M'):
        from k2_additional import additional,window
        a=window()[:30] if group=='K' else window()[30:]
        return [additional/f'{k}.npz' for k in a if k not in gaps[group]]
    plan=pd.read_csv(archive95/'c9a-plan.csv')
    return [left/f'{j}.npz' for j in plan[plan.batch==group]['index']]
def calculate_group(group):
    paths=names(group)
    assert len(paths)==(30-len(gaps[group]) if group in "KM" else 27) and all(p.is_file() for p in paths)
    f=Field(paths=paths,curve=spline())
    assert len(f.t)==len(paths)
    print('data',group,len(f.t),min(f.t),max(f.t),time.ctime(),flush=True)
    rows=[]
    for p in sorted(paths):
        with np.load(p,allow_pickle=False) as data:
            rows.append(dict(index=int(p.stem),frame=str(data['filename']),digest=str(data['sha256']),
                        tdb=float(data['tdb']),quality=int(data['quality'])))
    pd.DataFrame(rows).to_csv(deep/('visits-'+group+'.csv'),index=False)
    p,q,stats=process(f.a,9)
    z=models()
    xy=coords(f,z,spline())
    shifts=np.mgrid[-8:9,-8:9].reshape(2,-1).T*3.
    shifts=np.r_[[[0.,0.]],shifts[norm(shifts)>=6.]]
    m=(xy[:,:,None]+shifts[None,None]).reshape(len(xy),-1,2)
    _,_,signal,w=sample(p,q,m)
    dims=(len(f.t),len(z),len(shifts))
    np.savez_compressed(deep/('sample-'+group+'.npz'),t=f.t,xy=xy+[f.x,f.y],shifts=shifts,
                        trial=z.trial.to_numpy(int),signal=signal.reshape(dims),w=w.reshape(dims))
def evaluate(groups,folder=archive95,save=False):
    trial=models().trial.to_numpy(int)
    signals=[];weights=[]
    for g in groups:
        with np.load(folder/('sample-'+g+'.npz'),allow_pickle=False) as a:
            assert np.array_equal(a['trial'],trial)
            assert np.all(a['shifts'][0]==0)
            signals.append(a['signal'])
            weights.append(a['w'])
    v=np.concatenate(signals);w=np.concatenate(weights)
    def score(v,w):
        return np.sum(np.clip(v,-4.5,4.5)*w,axis=0)/np.maximum(1.e-6,np.sqrt((w*w).sum(axis=0)))
    s=score(v,w)
    count=(w>.01).sum(axis=0)
    good=(count[:,1:]>=np.maximum(13*len(groups),count[:,:1]-3))
    ok=count[:,0]>=13*len(groups)
    d=pd.DataFrame(dict(trial=trial,n=count[:,0],score=np.where(ok,s[:,0],np.nan),
            positive=((v[:,:,0]>0)&(w[:,:,0]>.01)).sum(axis=0),
            above=((s[:,1:]>=s[:,:1])&good).sum(axis=1),controls=good.sum(axis=1)))
    for group,a,b in zip(groups,signals,weights):d[group]=score(a,b)[:,0]
    for cut in [2.,2.5,3.,3.5,4.]:
        print(groups,cut,'actual',sum(d.score>cut),'translated',round(((s[ok,1:]>cut)&good[ok]).sum()/good[ok].sum()*ok.sum(),3),flush=True)
    print(groups,'usable',int(ok.sum()),flush=True)
    print(d[ok].sort_values('score',ascending=False).round(3).to_string(index=False),flush=True)
    if save:d.to_csv(folder/('scores-'+groups+'.csv'),index=False)
    return d
def monitor(minutes=120,batches="IJ"):
    end=time.monotonic()+minutes*60
    for group in batches:
        paths=names(group)
        while not stop() and time.monotonic()<end and not all(p.exists() for p in paths):time.sleep(47)
        if stop() or not all(p.exists() for p in paths):return
        if not (deep/('sample-'+group+'.npz')).exists():calculate_group(group)
        evaluate(group,deep,True)
    evaluate(batches,deep,True)
if __name__=='__main__':
    if '--monitor' in sys.argv:monitor(batches='KM' if '--middle' in sys.argv else 'IJ')
    else:
        for g in sys.argv[1:]:evaluate(g)
