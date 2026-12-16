"""Require a distinct fourth night beyond the 2019 arc plus two separately fitted apparitions."""
from decam_brighttest import *
from scipy.spatial import cKDTree
def update(p):
    d=prepare(p)
    s=pd.read_csv(p/'family.csv')
    x=pd.read_csv(p/'motion.csv')
    a=pd.read_csv(p/'bridge.csv.gz').drop_duplicates('id').set_index('id')
    b=pd.read_csv(p/'repeats.csv')
    b=b[(abs(b.dt)>173)&(b.gap<10)].copy()
    b['key']=[tuple(sorted(r)) for r in b[['seed','other']].to_numpy()]
    b=b.drop_duplicates('key').reset_index(drop=True)
    print('catalog',len(d),'seeds',len(a),'pairs to update',len(b),flush=True)
    if not len(b):return
    k=len(b)
    g=d.set_index('id')
    aa=g.loc[b.seed]
    bb=g.loc[b.other]
    t=np.c_[np.broadcast_to(x.mjd.to_numpy(),(k,len(x))),aa.mid,bb.mid]
    v=np.concatenate([np.broadcast_to(vec(x.ra,x.dec),(k,len(x),3)),vec(aa.ra,aa.dec)[:,None,:],vec(bb.ra,bb.dec)[:,None,:]],axis=1)
    o=observer(t.ravel(),'W84').reshape(v.shape)
    dt=tdb(t.ravel()).reshape(t.shape)-s.epoch.iloc[0]
    state=a.loc[b.seed,statecols].to_numpy().copy()
    best,loss=refine(state,dt,o,v)
    pred=predict(best,dt,o)[0]
    err=AS*norm(pred-v)
    b['err']=err[:,-2:].max(axis=1)
    b['final']=loss
    b['n1']=aa.night.to_numpy()
    b['n2']=bb.night.to_numpy()
    b['dist']=norm(best[:,:3])
    b['H']=x.V.median()-10*np.log10(b.dist)
    b['spread']=np.max(abs(b[['V','V2']].to_numpy()-x.V.median()),axis=1)
    b[statecols]=best
    passed=b[(b.err<.8)&(b.final<.3)&(b.spread<1.15)].copy()
    print('pass',len(passed),'max distance',passed.dist.max(),flush=True)
    return d,s,passed
def predict_extra(d,s,b,limit=4.):
    frames=[]
    for n,h in d.groupby('night'):
        a=b[(b.n1!=n)&(b.n2!=n)]
        if not len(a):continue
        t=h.mid.to_numpy()
        # Use a cubic in time for the short, smoothly varying topocentric arc.
        from scipy.interpolate import CubicSpline
        grid=np.linspace(t.min()-.002,t.max()+.002,8)
        u=predict(a[statecols].to_numpy(),tdb(grid)-s.epoch.iloc[0],observer(grid,'W84'))[0]
        v=vec(h.ra,h.dec)
        tree=cKDTree(v)
        mean=u.mean(axis=1)
        hits=tree.query_ball_point(mean,norm(u-mean[:,None,:]).max(axis=1)+(limit+1.)/AS)
        ii=np.repeat(np.arange(len(a)),list(map(len,hits)))
        if not len(ii):continue
        jj=np.concatenate(hits).astype(int)
        c=CubicSpline(grid,u,axis=1)
        ix=np.clip(np.searchsorted(grid,t[jj])-1,0,len(grid)-2)
        q=(t[jj]-grid[ix])[:,None]
        delta=c.c[:,ix,ii,:]
        predicted=((delta[0]*q+delta[1])*q+delta[2])*q+delta[3]
        miss=AS*norm(predicted-v[jj])
        keep=miss<limit
        if not keep.any():continue
        z=a.iloc[ii[keep]].copy()
        add=h.iloc[jj[keep]]
        z['third']=add.id.to_numpy()
        z['V3']=add.V.to_numpy()
        z['n3']=n
        z['miss']=miss[keep]
        z['minDays']=np.minimum(abs(n-z.n1),abs(n-z.n2))
        frames.append(z)
    if not frames:return pd.DataFrame()
    return pd.concat(frames).sort_values('miss')
def run_test(p=base):
    data=update(p)
    if data is None:return
    d,s,b=data
    c=predict_extra(d,s,b,9.)
    if not len(c):
        print('no matches')
        return
    c.to_csv(p/'predicted.csv',index=False)
    print('third appearances',len(c),'under 1 arcsec',sum(c.miss<1.),'different seasons',sum((c.miss<1)&(c.minDays>165)),flush=True)
    cols=['seed','other','third','n1','n2','n3','miss','dist','H','spread','V3']
    print(c[cols].head(7).round(3).to_string(index=False),flush=True)
if __name__=='__main__':run_test()
