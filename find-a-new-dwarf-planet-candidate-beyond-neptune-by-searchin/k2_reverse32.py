"""Measure repeatability of the unphysical reverse-motion peaks on P, Q and R."""
from k2_second_test import *
from k2_dense_refine import combine
def freeze_reverse():
    folder=area(32)
    a=pd.read_csv(folder/'reverse-refined.csv')
    times=pd.read_csv(folder/'epochs.csv')
    f=field([sorted(dataset(32))[16]])
    assert abs(f.epoch-times.tdb.iat[16])<1.e-8
    # Undo the reflection of the displacement before imposing bound motion,
    # then reflect the projected predictions about the original fixed sky ray.
    a[['dx','dy','sx','sy']]*=-1.
    z=grid_states(f,a,np.ptp(times.tdb.to_numpy()),number=9)
    r=z[z.path==4].copy()
    xy=a.set_index('trial').loc[r.trial,['x','y']].to_numpy()
    r['fixed_ra'],r['fixed_dec']=f.ref.all_pix2world(xy+[f.x,f.y],0).T
    print('reverse predictions',len(r),flush=True)
    r.to_csv(folder/'anti.csv',index=False)
def build_reverse(g):
    folder=area(32)
    z=pd.read_csv(folder/'anti.csv')
    files=get_paths(g)
    f=field(files)
    assert len(f.t)==21
    p,q,_=process(f.a,7)
    fixed=z[['fixed_ra','fixed_dec']].to_numpy()
    u=np.stack([w.all_world2pix(fixed,0,quiet=True) for w in f.w])-[f.x,f.y]
    xy=2.*u-coords(f,z,spline())
    _,_,s,w=sample(p,q,xy)
    np.savez_compressed(folder/('anti-'+g+'.npz'),trial=z.trial.to_numpy(),signal=s,weight=w)
def compare32(groups,folder=reserved):
    for name in ('forward','reverse'):
        trial=paths32(folder).trial if name=='forward' else pd.read_csv(folder/'anti.csv').trial
        ranking=pd.read_csv(folder/(name+'-refined.csv')).set_index('trial').loc[trial].copy()
        signal=[];weight=[];ok=np.ones(len(trial),bool)
        for group in groups:
            key='val-' if name=='forward' else 'anti-'
            with np.load(folder/(key+group+'.npz'),allow_pickle=False) as d:
                assert np.array_equal(trial,d['trial'])
                v=d['signal']
                w=d['weight']
                signal.append(v);weight.append(w)
                ranking[group]=combine(v,w)
                ok&=(w>.01).sum(axis=0)>=10
        s=np.vstack(signal);w=np.vstack(weight)
        ok&=(w>.01).sum(axis=0)>=12*len(groups)
        ranking['test']=combine(s,w)
        ranking['joint']=(ranking.score*np.sqrt(32.)+ranking.test*np.sqrt(len(s)))/np.sqrt(32.+len(s))
        a=ranking[ok]
        print(name,groups,len(a),'positive',sum(a.test>0.),'avg',round(a.test.mean(),3),
              'scatter',round(a.test.std(),3),flush=True)
        print('test',[(k,int(sum(a.test>k))) for k in [2.,2.5,3.,3.5,4.,4.5,5.]],flush=True)
        print('joint',[(k,int(sum(a.joint>k))) for k in [5.5,6.,6.5,7.,7.5]],flush=True)
        print(a.nlargest(5,'joint')[['rho','score','weakest']+list(groups)+['test','joint']].round(3),flush=True)
def observe():
    freeze_reverse()
    end=time.monotonic()+120.*60.
    for j,g in enumerate('PQR'):
        while not stop() and time.monotonic()<end and not (area(32)/('val-'+g+'.npz')).is_file():time.sleep(46)
        if stop() or time.monotonic()>=end:return
        if not (area(32)/('anti-'+g+'.npz')).is_file():build_reverse(g)
        compare32('PQR'[:j+1],area(32))
if __name__=='__main__':
    if '--monitor' in sys.argv:observe()
    else:
        for groups in sys.argv[1:]:compare32(groups)
