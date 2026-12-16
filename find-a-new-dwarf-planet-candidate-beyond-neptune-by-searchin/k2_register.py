"""Independent local astrometry using the bright stars around the K2 track."""
from k2_astrometry import *
from k2_na6test import fixed_path
def translate(coords,frame):
    off=frame[['x','y']].to_numpy()-coords
    value=frame[['dx','dy']].to_numpy()
    order=np.argsort(norm(off))[:60]
    assert len(order)>=15
    residual=value[order]
    center=np.median(residual,axis=0)
    for _ in range(4):
        robust=norm(residual-center)<=max(.18,np.median(norm(residual-center))*2.75)
        center=np.median(residual[robust],axis=0)
    scatter=np.median(abs(residual[robust]-center),axis=0)*1.4826
    return [*center,*scatter,robust.sum(),norm(off[order[-1]])]
def corrections(label,z):
    a=read_maps(label)
    xy=directions(a,fixed_path())[:,0]+a['origin']
    d=pd.read_csv(lead/(label+'.csv'))
    assert np.max(np.abs(d.tdb.to_numpy()-a['t']))<1.e-8
    rows=[]
    for i,k in enumerate(d['index']):
        data=z[z.frame==k]
        rows.append([label,k,a['t'][i],*xy[i],*translate(xy[i],data)])
    return pd.DataFrame(rows,columns=['group','index','tdb','x','y','dx','dy','sx','sy','used','radius'])
def measure(parts,z,save=False):
    data=[]
    for g in parts:
        t=corrections(g,z)
        print(g,len(t),'local offset, scatter, stars',t[['dx','dy','sx','sy','used','radius']].median().round(3).to_list(),flush=True)
        data.append(t)
    frame=pd.concat(data,ignore_index=True)
    if save:frame.to_csv(alias/('local-'+parts+'.csv'),index=False)
    return frame
def apply(label,t):
    a=read_maps(label)
    rows=pd.concat([t[t.group==k] for k in label],ignore_index=True)
    assert np.max(np.abs(rows.tdb.to_numpy()-a['t']))<1.e-8
    xy=directions(a,fixed_path())
    shifts=rows[['dx','dy']].to_numpy()
    return a,xy+shifts[:,None]
def diagnostics(label,t):
    a,xy=apply(label,t)
    shift=np.mgrid[-8:9,-8:9].reshape(2,-1).T*2.
    shift=np.r_[[[0.,0.]],shift[norm(shift)>=4.5]]
    s,n,v,w=fixed(a,xy+shift[None])
    valid=(n>=n[0]-2)&(np.arange(len(n))>0)
    offsets=np.mgrid[-12:13,-12:13].reshape(2,-1).T*.125
    value=fixed(a,xy+offsets[None])[0]
    k=np.argmax(value)
    print(label,'corrected',round(s[0],3),n[0],'above',sum(s[valid]>=s[0]),sum(valid),
           'peak',round(value[k],3),offsets[k],flush=True)
    return dict(group=label,score=s[0],n=n[0],above=sum(s[valid]>=s[0]),total=sum(valid),
                peak=value[k],dx=offsets[k,0],dy=offsets[k,1])
if __name__=='__main__':
    parts=sys.argv[1]
    out=alias/('local-'+parts+'.csv')
    if '--stars' in sys.argv:calibrate(parts,1)
    if '--reduce' in sys.argv or '--stars' in sys.argv:
        frame=measure(parts,pd.read_csv(gaia/f'centers-{parts}.csv.gz'),True)
    else:frame=pd.read_csv(out)
    groups=[x for x in sys.argv[2:] if not x.startswith('--')]
    d=pd.DataFrame([diagnostics(g,frame) for g in groups])
    if '--save' in sys.argv:d.to_csv(alias/('shifted-'+parts+'.csv'),index=False)
