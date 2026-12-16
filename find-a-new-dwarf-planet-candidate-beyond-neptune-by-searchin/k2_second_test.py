"""Out-of-sample validation of the second detector's 32-frame search."""
from k2_second import *
reserved=Path('measurements/k2-test/channel32')
def get_paths(g):
    k='PQR'.index(g)
    return dataset(95)[32+21*k:53+21*k]
def paths32(folder):
    z=pd.read_csv(folder/'frozen.csv.gz')
    assert np.all(z.path.to_numpy().reshape(-1,9)==np.arange(9))
    return z[z.path==4].reset_index(drop=True)
def plan():
    folder=area(32)
    ids=pd.read_csv(folder/'epochs.csv')['index'].tolist()
    v=[]
    for g in 'PQR':
        a=get_paths(g)
        for p in a:
            v.append(dict(batch=g,index=int(p.stem)))
    assert len(v)==63 and len(set(ids+[x['index'] for x in v]))==95
    pd.DataFrame(v).to_csv(folder/'reserve.csv',index=False)
def build(g):
    folder=area(32)
    z=paths32(folder)
    files=get_paths(g)
    f=field(files)
    assert len(f.t)==21
    t=[]
    for p in sorted(files):
        with np.load(p,allow_pickle=False) as data:
            t.append(dict(index=int(p.stem),frame=str(data['filename']),digest=str(data['sha256']),
                          tdb=float(data['tdb']),quality=int(data['quality'])))
    df=pd.DataFrame(t)
    assert np.allclose(f.t,df.tdb,atol=1.e-8,rtol=0.)
    df.to_csv(folder/('frames-'+g+'.csv'),index=False)
    p,q,_=process(f.a,7)
    xy=coords(f,z,spline())
    shifts=np.mgrid[-3:4,-3:4].reshape(2,-1).T*8.
    assert (shifts[24]==0.).all()
    num=[];den=[];cnt=[]
    for i,shift in enumerate(shifts):
        if stop():raise SystemExit
        _,n,s,w=sample(p,q,xy+shift)
        if i==24:
            signal=s
            weight=w
        num.append((np.clip(s,-4.5,4.5)*w).sum(axis=0))
        den.append((w*w).sum(axis=0))
        cnt.append(n)
    np.savez_compressed(folder/('val-'+g+'.npz'),trial=z.trial.to_numpy(),offsets=shifts,
                   num=np.stack(num),den=np.stack(den),cnt=np.array(cnt,dtype='uint8'),
                   signal=signal,weight=weight)
def check(groups='PQR',folder=reserved,save=False):
    z=paths32(folder)
    d=pd.read_csv(folder/'forward-refined.csv').set_index('trial').loc[z.trial].reset_index()
    d['range_mid']=z.rho
    x=[];y=[];ok=[];n=[]
    for g in groups:
        with np.load(folder/('val-'+g+'.npz'),allow_pickle=False) as r:
            assert np.array_equal(z.trial,r['trial']) and (r['offsets'][24]==0.).all()
            num,den=r['num'],r['den']
            assert np.allclose(num[24],(np.clip(r['signal'],-4.5,4.5)*r['weight']).sum(axis=0),atol=2.e-6)
            assert np.allclose(den[24],(r['weight']**2).sum(axis=0),atol=2.e-6)
            d[g]=num[24]/np.maximum(1.e-6,np.sqrt(den[24]))
            x.append(num); y.append(den);ok.append(r['cnt']>=10);n.append(r['cnt'])
    score=np.sum(x,axis=0)/np.maximum(1.e-6,np.sqrt(np.sum(y,axis=0)))
    cnt=np.sum(n,axis=0)
    good=np.all(ok,axis=0)&(cnt>=12*len(groups))
    d['valid2']=cnt[24]
    d['test']=np.where(good[24],score[24],np.nan)
    d['joint']=(d.score*np.sqrt(32.)+d.test*np.sqrt(21.*len(groups)))/np.sqrt(32.+21.*len(groups))
    d['controls']=good.sum(axis=0)-good[24]
    d['above']=((score>=score[24])&good).sum(axis=0)-good[24]
    usable=np.isfinite(d.test.to_numpy())
    print(groups,'usable',int(sum(usable)),'positive',int(sum(d.test>0.)),flush=True)
    for cut in [2.5,3.,3.5,4.,4.5,5.]:
        other=np.delete(good[:,usable],24,axis=0)
        s=np.delete(score[:,usable],24,axis=0)
        expected=np.sum((s>cut)&other)/max(1,other.sum())*usable.sum()
        print(cut,int(sum(d.test>cut)),round(expected,3),flush=True)
    show=['trial','score','weakest','range_mid']+list(groups)+['test','above','controls','joint']
    print(d[usable].nlargest(12,'joint')[show].round(3).to_string(index=False),flush=True)
    if save:d.to_csv(folder/('test-'+groups+'.csv'),index=False)
    return d
def run(groups='PQR',minutes=130):
    end=time.monotonic()+60.*minutes
    for i,g in enumerate(groups):
        while not stop() and time.monotonic()<end and not all(p.is_file() for p in get_paths(g)):
            time.sleep(38)
        if stop() or not all(p.is_file() for p in get_paths(g)):return
        if not (area(32)/('val-'+g+'.npz')).exists():build(g)
        check(groups[:i+1],area(32),True)
if __name__=='__main__':
    if '--plan' in sys.argv:plan()
    elif '--monitor' in sys.argv:run()
    else:check(sys.argv[1] if len(sys.argv)>1 else 'PQR')
