"""Test additional Rubin nights by reoptimizing at each held-out position."""
from rubin_decascan import *
from season_fifth import refine
def refine_scan():
    t=pd.read_csv(w/'bounds.csv').set_index('trial')
    a=pd.read_csv(w/'alerts.csv.gz')
    d=pd.read_csv(w/'scan.csv.gz')
    parts=[]
    for j,h in d[d['repeat']==0].groupby('trial'):
        r=t.loc[j]
        x=a[a.cluster.isin([r.start,r.end])]
        u=vec(h.ra,h.dec)
        target=unit(u+np.einsum('ni,nij->nj',offsets[h.control],basis(u)[:,:2])/AS)
        s=pd.read_csv(w/f'profile-{j}.csv.gz').loc[h.model,statecols].to_numpy()
        def add(v,u):return np.concatenate([np.broadcast_to(v,(len(h),)+v.shape),u[:,None]],axis=1)
        dt=tdb(add(x.mjd.to_numpy(),h.utc.to_numpy()))-r.epoch
        truth=add(vec(x.ra,x.dec),target)
        obs=add(observer(x.mjd.to_numpy(),'X05'),observer(h.utc.to_numpy(),'X05'))
        best,err=refine(s,dt,obs,truth)
        b=h.copy()
        b['fitra'],b['fitdec']=lonlat(target)
        b['error']=err
        b[statecols]=best
        parts.append(b)
    y=pd.concat(parts,ignore_index=True).sort_values(['control','error'])
    y.to_csv(w/'two-body.csv.gz',index=False)
    k=y[(y.error<.36)|((y.sep<.75)&(y.error<.7))]
    print('trials',len(y),'refits',len(k),k.control.value_counts().to_dict(),flush=True)
    g=Gravity(60600.,61600.)
    data=[]
    for _,b in k.iterrows():
        if stop():return
        r=t.loc[b.trial]
        x=a[a.cluster.isin([r.start,r.end])]
        f=Fit(np.r_[x.mjd,b.utc],'X05',np.r_[x.ra,b.fitra],np.r_[x.dec,b.fitdec],np.r_[x.sig,b.sig],epoch=r.epoch)
        f.g=g
        try:f.solve(b[statecols].to_numpy(float))
        except (ValueError,RuntimeError,ArithmeticError,np.linalg.LinAlgError):continue
        el=elements(f.state)
        H=r.V-5*np.log10(el['r']*norm(f.state[:3]-f.obs).mean())
        p=chi2.sf(f.chi2,2*len(f.t)-6)
        valid=p>.001 and el['q']>14 and el['e']<1 and el['r']>27
        # iterrows can silently cast a long integer to float.
        mid=y.at[b.name,'measurement_id']
        data.append(dict(trial=int(b.trial),extra=mid,control=int(b.control),gap=b.gap,sep=b.sep,**el,
            H=H,p=p,rms=f.rms,epoch=f.epoch,**dict(zip(statecols,f.state)),valid=valid))
        if valid and not b.control:print('pass',int(b.trial),mid,np.round([b.gap,f.rms,H,el['q'],el['e']],4),flush=True)
        if len(data)%50==0:pd.DataFrame(data).to_csv(w/'tested.csv',index=False)
    z=pd.DataFrame(data)
    z.to_csv(w/'tested.csv',index=False)
    print(z.groupby('control').valid.agg(['size','sum']),flush=True)
if __name__=='__main__':refine_scan()
