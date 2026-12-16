"""Keep the discovery ranking, first follow-up and future data distinct for trial 486."""
from k2_extend import *
from scipy.optimize import minimize
lead=tag/'trial486'
trial=486
cut=np.s_[20:532,268:780]
def sample_sets():
    A=pd.read_csv(tag/'manifest.csv')['index']
    path=lead/'B.csv'
    if not path.exists():path=wide/'group-BC-27-9'/'visits.csv'
    B=pd.read_csv(path)['index']
    allkeys=set(pd.read_csv(tag/'plan.csv')['index'])
    assert len(B)==27 and set(B)<=allkeys
    remaining=sorted(allkeys-set(B))
    return A.to_list(),B.to_list(),remaining
def hypotheses():
    return pd.read_csv(tag/'models.csv').iloc[[trial-1]]
def keep_maps(paths,label,rank,rect=cut,center_model=None):
    f=Field(paths=paths,rect=rect,curve=spline())
    p,q,stats=process(f.a,rank)
    z=hypotheses() if center_model is None else center_model
    xy=coords(f,z,spline())[:,0]
    print(label,len(f.t),xy.min(axis=0),xy.max(axis=0),flush=True)
    anchor=np.rint(xy).astype(int)
    i,j=np.mgrid[-26:27,-26:27]
    data=[]
    for a,b,r in zip(p,q,anchor):
        xx=r[0]+j
        yy=r[1]+i
        assert xx.min()>=0 and yy.min()>=0 and xx.max()<a.shape[1] and yy.max()<a.shape[0]
        data.append([a[yy,xx],b[yy,xx]])
    data=np.stack(data)
    np.savez_compressed(lead/(label+'.npz'),p=data[:,0],w=data[:,1],xy=xy-anchor+26.,
       origin=anchor+[f.x-26,f.y-26],header=np.array([h.tostring() for h in f.h]),t=f.t)
    rows=[]
    for path in sorted(paths):
        with np.load(path,allow_pickle=False) as d:
            rows.append(dict(index=int(d['index']),frame=str(d['filename']),digest=str(d['sha256']),
                     bjd=float(d['bjd']),tdb=float(d['tdb']),quality=int(d['quality'])))
    pd.DataFrame(rows).to_csv(lead/(label+'.csv'),index=False)
def freeze_lead():
    lead.mkdir(exist_ok=True)
    A,B,C=sample_sets()
    keep_maps([root/f'{k}.npz' for k in A],'A',10)
    keep_maps([root/f'{k}.npz' for k in B],'B',9)
    pd.DataFrame(dict(index=C)).to_csv(lead/'remaining.csv',index=False)
    pd.DataFrame(dict(index=choose())).to_csv(lead/'earlier.csv',index=False)
def read_maps(labels):
    rows=[]
    for key in labels:
        with np.load(lead/(key+'.npz'),allow_pickle=False) as f:
            rows.append({k:f[k] for k in f.files})
    return {k:np.concatenate([r[k] for r in rows],axis=0) for k in rows[0]}
def fixed(a,paths=None):
    if paths is None:paths=a['xy'][:,None]
    return sample(a['p'],a['w'],paths)

def profile_image(a,step=.25):
    o=np.arange(-4.,4.01,step)
    offsets=np.stack(np.meshgrid(o,o),axis=-1)
    v=fixed(a,a['xy'][:,None]+offsets.reshape(1,-1,2))[0].reshape(len(o),len(o))
    best=np.unravel_index(v.argmax(),v.shape)
    return v,offsets[best]
def test_offset(a,params):
    t=(a['t']-57566.536894)/2.9
    design=np.stack([np.ones_like(t),t],axis=1)
    off=design@params.reshape(2,2)
    return fixed(a,(a['xy']+off)[:,None])[0][0]
def refine(a):
    def fun(x):return -test_offset(a,x)
    return minimize(fun,np.zeros(4),method='Powell',bounds=[(-1.5,1.5)]*4,
                options=dict(xtol=.002,ftol=.0001)).x
def summarize():
    samples={}
    for label in ['A','B','AB']:
        a=read_maps(label)
        s,n,v,w=fixed(a)
        params=refine(a)
        samples[label]=params
        img,off=profile_image(a)
        print(label,'fixed',s,n,'peak',off,img.max(),'refined',params.round(3),test_offset(a,params))
        print(img[4::4,4::4].round(1))
        print('median weight',np.median(w[w>.01]))
    for l,m in [('A','B'),('B','A')]:
        print('tuned',l,'tested',m,test_offset(read_maps(m),samples[l]))
    return samples
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze_lead()
    summarize()
