"""Use within-night image motion to predict pixels on earlier DECam nights."""
from decam_endpointvelocity import *
def grid_bank(x,g):
    t0,u,v,err,vo=motion(x)
    epoch=tdb(np.array([t0]))[0]
    a=observer(np.array([t0]),'W84')[0]
    vo-=u*(u@vo)
    b=basis(u)[:2]
    d=np.geomspace(29.,145.,126)
    rho=np.sqrt(d*d-a@a+(a@u)**2)-u@a
    parts=[]
    for i in range(0,len(g),1024):
        k=g.iloc[i:i+1024]
        slope=k[['vx','vy']].to_numpy()
        speed=24.*slope@b/AS
        e=norm(vo+speed[:,None]*rho[:,None])**2/(2*SYSTEM/d)
        ok=e<.999
        take=np.flatnonzero(ok.any(axis=1))
        for f in [0.,.25,.5,.75,1.]:
            left=ok[take].argmax(axis=1)
            right=len(d)-1-ok[take,::-1].argmax(axis=1)
            j=np.rint(left+(right-left)*f).astype(int)
            vel=vo+speed[take]*rho[j,None]
            pos=a+rho[j,None]*(u+vel/C)
            z=pd.DataFrame(np.c_[pos,vel],columns=statecols)
            z['r']=d[j]
            z['index']=k.index.to_numpy()[take]
            z['epoch']=epoch
            parts.append(z)
    s=pd.concat(parts).drop_duplicates(['index','r'])
    return s.merge(g.rename(columns={'vx':'mx','vy':'my','z':'scale'}),left_on='index',right_index=True).reset_index(drop=True)
def lookup(p,w,r,u):
    files=[p,w/'other']
    l=[]
    for d in files:
        if not (d/f'{r.expnum}.fits').exists():continue
        l.append(sample(d,r,np.column_stack(lonlat(u))))
    v=l[0]
    for q in l[1:]:v=np.where(np.isfinite(v),v,q)
    return v
def check(w,grid=None):
    x=pd.read_csv(w/'motion.csv').iloc[:11]
    g=velocity(w,grid)
    g=g[(g.loss<0)&(g.z<6.)&(g['mean']>2.5)&(g.edge>1.)].copy()
    print('velocity bins',len(g),flush=True)
    s=grid_bank(x,g)
    needed=[891453,891454,891068,891069,891070]
    p=w/'chips'
    d=pd.read_csv(w/'pixels.csv')
    d=d[d.expnum.isin(needed)]
    t=d.mid.to_numpy()
    pred=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iloc[0],observer(t,'W84'))[0]
    for k,r in enumerate(d.itertuples()):
        s[str(r.expnum)]=lookup(p,w,r,pred[:,k])
    s['early']=s[['891068','891069','891070']].mean(axis=1,skipna=False)
    s['late']=s[['891453','891454']].mean(axis=1,skipna=False)
    s['weak']=s[['early','late']].min(axis=1,skipna=False)
    s['joint']=s.raw+s.early.clip(-6,6)*3.+s.late.clip(-6,6)*2.
    print('states',len(s),'in frame',s.weak.count(),'all>3',sum(s.weak>3.),flush=True)
    fields=['mx','my','r','scale','mean','edge','early','late','weak']+list(map(str,needed))
    for key in ['late','weak','joint']:
        q=s.dropna(subset=[key]).sort_values(key,ascending=False)
        if not len(q):continue
        v=q.iloc[0]
        near=np.hypot(q.mx-v.mx,q.my-v.my)<.08
        print(key,pd.concat([q.head(1),q[~near].head(1)])[fields].round(3).to_string(index=False))
    return s
if __name__=='__main__':check(area/'4'/'106231_13010'/'broad')
