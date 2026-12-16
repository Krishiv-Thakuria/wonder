"""Revisit the brightest surviving 32-frame trial with a free angular acceleration."""
from k2_overlap import *
target=2
rect=np.s_[20:410,774:1112]
tag=hold/'long'
def extract():
    z,t,signal,wt=models()
    f=Field(paths=files(32),rect=rect)
    assert np.allclose(t,f.t,rtol=0,atol=1.e-6)
    p,q,diag=process(f.a,10)
    xy=coords(f,z[z.trial==target],spline())[:,0]
    anchor=np.rint(xy).astype(int)
    i,j=np.mgrid[-18:42,-18:84]
    tiles=[]
    for a,b in zip(p,anchor):
        xx=b[0]+j
        yy=b[1]+i
        good=(xx>=0)&(xx<a.shape[1])&(yy>=0)&(yy<a.shape[0])
        tiles.append(np.where(good,a[yy.clip(0,a.shape[0]-1),xx.clip(0,a.shape[1]-1)],0.))
    tag.mkdir(exist_ok=True)
    np.savez_compressed(tag/'fourth.npz',maps=np.stack(tiles),xy=xy-anchor+18.,
             origin=anchor+[f.x-18,f.y-18],header=np.array([h.tostring() for h in f.h]),t=f.t)
def track4():
    data=np.load(tag/'fourth.npz',allow_pickle=False)
    maps,nom,orig,t,headers=[data[k] for k in ('maps','xy','origin','t','header')]
    # The original fixed signal is concentrated between visits 16 and 25 (0-based).
    dt=t-t[20]
    design=np.c_[np.ones_like(dt),dt,.5*dt**2]
    b=init_curve(maps,nom,dt,abs(dt)<1.19)
    for limit in (1.19,1.45,1.85,2.4,3.,4.,4.):
        a=measure(maps,nom+design@b,t)
        sel=a[abs(a.t-t[20])<limit]
        j=sel.k.to_numpy()
        if len(j)<6:raise ValueError('too few detections')
        b=np.linalg.lstsq(design[j],sel[['px','py']].to_numpy()-nom[j],rcond=None)[0]
        print('window',limit,'offsets',b.round(2).tolist(),'measured',len(sel),flush=True)
    u=[]
    for r in a.itertuples():
        w=wcs(fits.Header.fromstring(str(headers[r.k])))
        u.append(w.all_pix2world([orig[r.k]+[r.px,r.py]],0)[0])
    a['ra'],a['dec']=np.array(u).T
    return a
def run4(save=False):
    a=track4()
    s=[]
    for label,grid in [('near',np.geomspace(.4,10.,240)),('distant',np.geomspace(25.,300.,94))]:
        b=profile(a,grid)
        if not len(b):
            print(label,'no admissible state');continue
        v=b.nsmallest(1,'rms').copy()
        v['region']=label
        print(label,len(b),v[['rho','r','rms']].to_numpy().round(4),flush=True)
        s.append(v)
    b=pd.concat(s,ignore_index=True)
    if save:
        a.to_csv(tag/'centers.csv',index=False)
        b.to_csv(tag/'fits.csv',index=False)
    return b
if __name__=='__main__':
    if '--freeze' in sys.argv:extract()
    run4('--freeze' in sys.argv)
