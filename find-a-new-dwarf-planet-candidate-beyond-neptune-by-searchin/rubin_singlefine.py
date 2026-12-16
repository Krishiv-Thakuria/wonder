"""Resolve confusion in shared-alert components using individual orbit families."""
from rubin_singlegroups import *
folder=home/'fine'
def narrow(x,bound,wide=False):
    nr=610 if wide else 245
    nv=41 if wide else 15
    b=profile(x,nr=nr,nv=nv,site='X05',bounds=bound)
    if not len(b):return b
    s=b[b.delta<18].copy()
    lo=max(bound[0],min(s.r)*.991)
    hi=min(bound[1],max(s.r)*1.009)
    if lo>=hi:return b
    if hi/lo<.69*(bound[1]/bound[0])+0.31:
        more=profile(x,nr=nr,nv=nv+4,site='X05',bounds=(lo,hi))
        if len(more) and more.chi.min()<b.chi.min()+.02:b=more
    return b
def rescore(a,geom,ix,s,near):
    t,u,o,v=geom
    assert np.all(np.isin(ix,near))
    k=t[near]
    ts,ii,ind=np.unique(k,return_index=True,return_inverse=True)
    grid=s.iloc[np.unique(np.r_[np.arange(min(6,len(s))),np.linspace(0,len(s)-1,min(180,len(s)),dtype=int)])]
    pts=grid[statecols].to_numpy()
    delta=ts-s.epoch.iat[0]
    pred=predict(pts,delta,o[near[ii]])[0]
    err=AS*norm(pred[:,ind]-u[near])
    sig=np.hypot(a.sig.to_numpy()[near],.112)
    val=(err/sig)**2
    inlier=val<12.25
    weight=inlier*np.exp(-val/14.)
    score=weight.sum(axis=1)+np.sum(inlier,axis=1)-.044*grid.delta.to_numpy()
    best=score.argmax()
    take=near[inlier[best]]
    return np.unique(np.r_[ix,take])
def run():
    folder.mkdir(exist_ok=True)
    a=prepare()
    d,z,g=groups(a)
    a['sig']=np.hypot(a.sig,.063)
    geom=geometry(a)
    t,u,o,mag=geom
    cat=Catalog()
    table=[];used=set();tried=set()
    for j in np.argsort(-z[:,5]):
        if stop():return
        ix=z[j,:3].astype(int)
        if j%100==0:print('at',j,'tested',len(tried),'sets',len(used),flush=True)
        group=g[j]
        key=tuple(np.round(u[ix].ravel()*12500.).astype(int))+tuple(a.night.to_numpy()[ix])
        if key in tried:continue
        tried.add(key)
        x=a.iloc[ix]
        bound=(max(26.,z[j,3]*.966),min(380.,z[j,4]*1.034))
        b=narrow(x,bound)
        if not len(b):continue
        b=b[b.delta<14]
        if b.chi.min()>33 or b.H.min()>6.51:continue
        near=d[d.label==group].index.to_numpy()
        ids=rescore(a,geom,ix,b,near)
        labels=tuple(ids)
        if labels in used:continue
        used.add(labels)
        y=a.iloc[ids]
        q=narrow(y,bound,True)
        if not len(q):continue
        q=q[q.delta<12].copy()
        r=q.iloc[0]
        if r.chi>27+3*len(ids) or q.H.min()>6.42:continue
        name,sep=cat.near(y.mjd.iat[0],'X05',y.ra.iat[0],y.dec.iat[0],1)[0]
        table.append(dict(trial=j,label=group,n=len(y),nights=y.night.nunique(),start=y.mjd.iat[0],days=np.ptp(y.mjd),
           V=y.V.median(),r=r.r,rms=r.rms,chi=r.chi,H=r.H,Hmin=q.H.min(),Hmax=q.H.max(),q=elements(r[statecols].to_numpy(float))['q'],
           prior=name,near=sep,idx=' '.join(map(str,labels)),epoch=r.epoch,**r[statecols].to_dict()))
        if q.H.min()<6.14:
            q.iloc[:3000].to_csv(folder/f'{j}.csv.gz',index=False)
        if len(table)%10==0:pd.DataFrame(table).to_csv(folder/'pre.csv',index=False)
    x=pd.DataFrame(table).sort_values('H')
    x.to_csv(folder/'results.csv',index=False)
    print('tried',len(tried),'sets',len(used),'kept',len(x),flush=True)
    print(x[x.near>8].iloc[:16,:16].round(3).to_string(index=False))
if __name__=='__main__':run()
