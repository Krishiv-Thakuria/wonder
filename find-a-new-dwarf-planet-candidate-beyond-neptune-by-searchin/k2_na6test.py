"""Offset controls and injected sources for the fixed 2026 NA6 orbit."""
from k2_na6 import *
from k2_reserved import inputs
from k2_previous import previous
def fixed_path():
    a=pd.read_csv(alias/'solutions.csv')
    return a[a.err==.1].reset_index(drop=True)
def paths_for(label):
    if label in 'GH':
        visits=pd.read_csv(alias/'previous.csv')
        return [previous/f'{j}.npz' for j in visits[visits.group==label]['index']]
    return inputs(label)
def test(labels,save=False):
    data=read_maps(labels)
    z=fixed_path()
    xy=directions(data,z)
    shifts=np.mgrid[-8:9,-8:9].reshape(2,-1).T*2.
    shifts=np.r_[[[0.,0.]],shifts[norm(shifts)>=4.5]]
    s,n,v,w=fixed(data,xy+shifts[None])
    use=(n>=max(8,n[0]-2))&(np.arange(len(n))>0)
    q=np.clip(v[:,0],-5.,5.)*w[:,0]
    r=w[:,0]**2
    loo=(q.sum()-q)/np.sqrt(np.maximum(r.sum()-r,1e-10))
    print(labels,'score',s[0],n[0],'positive',sum((v[:,0]>0)&(w[:,0]>.01)),
             'controls',sum(s[use]>=s[0]),sum(use),'without one',loo.min(),loo.max(),flush=True)
    a=pd.DataFrame(dict(tdb=data['t'],x=xy[:,0,0]+data['origin'][:,0],y=xy[:,0,1]+data['origin'][:,1],
         value=v[:,0],weight=w[:,0],leave_one_out=loo))
    b=pd.DataFrame(dict(dx=shifts[:,0],dy=shifts[:,1],score=s,n=n,control=use))
    if save:
        a.to_csv(alias/(labels+'-values.csv'),index=False)
        b.to_csv(alias/(labels+'-controls.csv'),index=False)
    return a,b

def field(label):
    rect=cut if label in 'CDEF' else np.s_[20:532,12:524]
    f=Field(paths=paths_for(label),rect=rect,curve=spline())
    assert len(f.t)==len(paths_for(label))
    return f
def inject(label,save=False):
    f=field(label)
    xy=coords(f,fixed_path(),spline())
    # Empty central hole. Keep sources well separated and far from the sky path.
    off=np.mgrid[-4:5,-4:5].reshape(2,-1).T*12.
    off=off[norm(off)>=15.]
    moves=xy+off[None]
    ny,nx=f.a.shape[1:]
    use=((moves.min(axis=0)>6)&(moves.max(axis=0)<[nx-7,ny-7])).all(axis=1)
    moves=moves[:,use]
    out=pd.DataFrame(off[use],columns=['dx','dy'])
    for flux in (0.,13.):
        cube=f.a if not flux else f.inject(moves,np.full(moves.shape[1],flux))
        p,w,_=process(cube,7)
        s,n,v,b=sample(p,w,moves)
        out[f's{int(flux)}']=s
        out[f'n{int(flux)}']=n
        if not flux:print('actual',sample(p,w,xy)[0],flush=True)
    a=out[(out.n0>=10)&(out.n13>=10)]
    print(label,'controls with support',len(a),'before and after',np.round(np.quantile(a[['s0','s13']],[.1,.5,.9],axis=0),2),
          'median gain',round((a.s13-a.s0).median(),2),flush=True)
    if save:out.to_csv(alias/(label+'-injection.csv'),index=False)
    return out
def save_previous(label):
    assert label in 'GH'
    keep_maps(paths_for(label),label,7,rect=np.s_[20:532,12:524],center_model=fixed_path())

def collect(minutes=180):
    deadline=time.monotonic()+60*minutes
    pending=set('DEFGH')
    while pending and time.monotonic()<deadline and not stop():
        for label in sorted(pending):
            if label in 'GH' and not (lead/(label+'.csv')).exists():
                if not all(p.is_file() for p in paths_for(label)):continue
                save_previous(label)
            if not (lead/(label+'.csv')).exists():continue
            print('new sample',label,time.ctime(),flush=True)
            test(label,True)
            inject(label,True)
            pending.remove(label)
        if pending:time.sleep(37)

if __name__=='__main__':
    if '--collect' in sys.argv:collect()
    for label in sys.argv[1:]:
        if label.startswith('--'):continue
        test(label,'--save' in sys.argv)
        if '--inject' in sys.argv:inject(label,'--save' in sys.argv)
