"""Trace bound short-arc families through all available grouped ZTF positions."""
from ztf_bendobs import *
from ztf_extra import offsets
def family(q,seed):
    a=arc(q)
    # Sweep across the full coarse support for the three mean positions.
    # Take a finer step near a very narrow minimum in range.
    lo=max(26.,seed.lo-1.6)
    hi=seed.hi+1.6
    z=np.linspace(lo,hi,720)
    w=np.linspace(-1.,1.,79)[:,None]*np.sqrt(2*SYSTEM/z)
    st,loss,err=a.profile(z,w)
    ok=negative(st)
    st,err=st[ok],err[ok]
    if not len(err):return None
    j=err.argmin()
    r=norm(st[j,:3])
    step=(hi-lo)/720
    vz=st[j,3:]@a.b[2]
    z=r+np.linspace(-2.5,2.5,100)*step
    w=vz+np.linspace(-.04,.04,61)[:,None]*np.sqrt(2*SYSTEM/r)
    s,l,e=a.profile(z,w)
    mask=negative(s)
    st=np.concatenate([st,s[mask]])
    err=np.r_[err,e[mask]]
    best=min(err)
    ids=np.flatnonzero(err**2<best**2+9*.25**2/len(q))
    if len(ids)>520:ids=np.r_[err.argmin(),ids[np.linspace(0,len(ids)-1,519).astype(int)]]
    return st[ids],a.epoch,best
class Survey:
    def __init__(self,d):
        self.d=d
        self.v=vec(d.ra,d.dec)
        self.t=d.mjd.to_numpy()
        self.zero=self.t.min()
        self.scale=152.
        self.tree=cKDTree(np.c_[AS*self.v,(self.t-self.zero)*self.scale])
        self.times=np.arange(self.t.min(),self.t.max()+12,12.)
        self.o=observer(self.times,'I41')
    def find(self,s,e,seen):
        ids=set()
        for start in range(0,len(s),100):
            u=predict(s[start:start+100],tdb(self.times)-e,self.o)[0]
            q=np.c_[AS*u.reshape(-1,3),np.tile((self.times-self.zero)*self.scale,len(u))]
            pairs=cKDTree(q).sparse_distance_matrix(self.tree,1990.,output_type='coo_matrix')
            ids.update(pairs.col)
        if not ids:return
        ix=np.array(sorted(ids))
        gap=np.min(abs(self.t[ix,None]-np.asarray(seen)[None,:]),axis=1)
        ix=ix[gap>.63]
        if not len(ix):return
        o=observer(self.t[ix],'I41')
        found=[]
        for i in range(0,len(ix),100):
            j=ix[i:i+100]
            v=predict(s,tdb(self.t[j])-e,o[i:i+100])[0]
            sep=AS*norm(v-self.v[j])
            k=sep.argmin(axis=0)
            miss=sep.min(axis=0)
            ok=miss<129.
            if not ok.any():continue
            h=self.d.iloc[j[ok]].copy()
            h['miss']=miss[ok]
            h['epoch']=e
            h[cols]=s[k[ok]]
            found.append(h)
        if found:return pd.concat(found,ignore_index=True).sort_values('miss')
def fit(x,y):
    n=len(y)
    xyz=np.concatenate([np.tile(vec(x.ra,x.dec),(n,1,1)),vec(y.ra,y.dec)[:,None,:]],axis=1)
    obs=np.concatenate([np.tile(observer(x.mjd.values,'I41'),(n,1,1)),observer(y.mjd.values,'I41')[:,None,:]],axis=1)
    dt=np.c_[np.tile(tdb(x.mjd.values),(n,1)),tdb(y.mjd.values)]-y.epoch.to_numpy()[:,None]
    st,_=refine(y[cols].to_numpy(copy=True),dt,obs,xyz)
    st,rms=refine(st,dt,obs,xyz)
    b=y.copy()
    b[cols]=st
    b['rms']=rms
    b['r']=norm(st[:,:3])
    return b
def search_all(source=home,output=home):
    d=pd.read_csv(source/'groups.csv.gz',low_memory=False)
    z=pd.read_csv(source/'full.csv').sort_values('rms')
    b=pd.read_csv(source/'alerts.csv')
    a=pd.read_csv(source/'fit.csv').set_index('trial')
    survey=Survey(d)
    stats=[]
    records0=[]
    for r in z.itertuples():
        if (ROOT/'halt').exists() or (home/'stop').exists():return
        x=b[b.oid.isin(r.ids.split())].drop_duplicates('candid').sort_values('mjd')
        w=family(x,a.loc[r.trial])
        row=dict(trial=r.trial,states=0,grid=0,close=0,fit=0)
        stats.append(row)
        if w is None:continue
        st,e,l=w
        row.update(states=len(st),grid=l)
        if l>.56:continue
        y=survey.find(st,e,x.mjd)
        if y is not None:
            u=fit(x,y)
            remain=u[(u.rms<.51)&(u.r>28)]
            records0.append(u.assign(trial=r.trial))
            row.update(close=len(y),fit=len(remain))
        print('trial',r.trial,'rms',round(l,4),'states',len(st),'close',row['close'],'refined',row['fit'],flush=True)
    v=pd.DataFrame(stats)
    v.to_csv(output/'spread.csv',index=False)
    print('totals',v.sum().to_dict(),flush=True)
    if records0:
        w=pd.concat(records0,ignore_index=True).sort_values('rms')
        w.to_csv(output/'possible.csv',index=False)
        print(w.head(8)[['id','mjd','prior','trial','r','miss','rms']].round(4).to_string(index=False))
if __name__=='__main__':search_all()
