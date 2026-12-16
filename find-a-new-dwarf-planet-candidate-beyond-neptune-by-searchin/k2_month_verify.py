"""Check the month-long search against direct sums and implanted curved tracks."""
from k2_month_refine import *
from k2_dense import compiled
def kernel():
    rng=np.random.default_rng(1932)
    n=173;h=42;w=58;k=17
    p=rng.normal(0.,2.,size=(n,h,w)).astype('f4')
    q=rng.uniform(-.04,.44,p.shape).astype('f4')
    # Two limiting cases with full signal and weight in every image.
    p[:,:,:3]=7.
    p[:,:,-3:]=-7.
    q[:,:,:3]=q[:,:,-3:]=.5
    a=quantize(p,q)
    d=rng.integers(-5,6,size=(k,n,2),dtype=np.int32)
    d[0]=0
    top=np.zeros((h,w),dtype='f4');ids=np.full((h,w),-1,dtype='i4')
    need=106
    proc=compiled()
    assert proc(a.ctypes.data,n,h,w,k,d.ctypes.data,0,w,0,h,need,top.ctypes.data,ids.ctypes.data)==0
    plane=np.pad(a,((0,0),(5,5),(5,5),(0,0)))
    values=[]
    for change in d:
        b=np.stack([im[5+y:5+y+h,5+x:5+x+w] for im,(x,y) in zip(plane,change)])
        s,t=b.sum(axis=0).transpose(2,0,1)
        ok=(b[:,:,:,1]>0).sum(axis=0)>=need
        values.append(np.where((s>0)&ok,s**2/np.maximum(1,t),0.))
    best=np.max(values,axis=0)
    assert np.allclose(best,top,rtol=2.e-6,atol=1.e-6)
    print('kernel',best.size,'locations',k,'templates',np.max(abs(np.sqrt(top)-np.sqrt(best)))*np.sqrt(1720.)/112.)
def simulated():
    folder=longdir if '--local' in sys.argv else longdata
    table=pd.read_csv(folder/'epochs.csv')
    f=geometry(table,folder)
    with np.load(folder/'coverage.npz',allow_pickle=False) as data:
        record=pd.read_csv(folder/'exact.csv')
        pos=record[['x','y']].to_numpy()
        ix=record['at'].to_numpy(int)
        ref=data['sample'][ix]
        grid=pd.read_csv(folder/'grid.csv').to_numpy()[data['index'][ix]]
        delta=f.tracks(pos,*ref.T)[0]-f.tracks(pos,*grid.T)[0]
        delta-=delta.mean(axis=0,keepdims=True)
        rms=np.sqrt((delta**2).sum(axis=2).mean(axis=0))
        print('projection RMS',np.quantile(rms,[.5,.9,.99,1.]))
        assert np.allclose(rms,record.rms,atol=1.e-6)
    a=pd.read_csv(folder/'grid.csv').sample(n=37,random_state=844).reset_index(drop=True)
    a['score']=0.
    a['x']=np.arange(len(a))*11+435
    a['y']=np.arange(len(a))*13+58
    for back in [False,True]:
        xy,_=traces(f,a,back)
        center=xy-xy.round()+5
        y,x=np.mgrid[0:11,0:11]
        u=center[...,0,None,None]+.31
        v=center[...,1,None,None]-.34
        maps=np.stack([np.exp(-((x-u)**2+(y-v)**2)/1.4),np.full(u.shape[:2]+(11,11),.22)]).astype('f4')
        d,s,w=fit(f,table,a,maps,center,back)
        print('test',back,'median changes',np.median(d.x-a.x),np.median(d.y-a.y),
               'error',d.max_error.max(),'gain',(d.score-d.direct).median())
        assert abs(np.median(d.x-a.x)-.31)<.05 and abs(np.median(d.y-a.y)+.34)<.05
        assert (d.score>d.direct).all() and d.max_error.max()<.05
if __name__=='__main__':
    base.mkdir(exist_ok=True,parents=True)
    kernel()
    simulated()
