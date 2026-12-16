"""Search adjacent-night trajectories for unselected nights in the full local cone."""
from decam_colortri import *
def predict_more(folder,arcs,y,ref):
    mags=y[[b+'mag' for b in colors]].to_numpy()
    errs=y[[b+'err' for b in colors]].to_numpy()
    v=np.where((mags<26.)&(errs>0)&(errs<.32),mags+np.array(list(colors.values())),np.nan)
    y=y.copy()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        y['V']=np.nanmedian(v,axis=1)
    u=vec(y.ra,y.dec)
    basis0=basis(vec(ref.ra,ref.dec))[:2,:]
    t,j=np.unique(y.mjd+.00065,return_inverse=True)
    q=observer(t,'W84')
    tt=tdb(t)
    byid=y.set_index('id')
    offsets=np.array([[0.,0.]]+[[i,k] for i in [-9.,0.,9.] for k in [-9.,0.,9.] if i or k])
    rows=[]
    for i,a in arcs.iterrows():
        z=predict(a[cols].to_numpy(float)[None],tt-a.epoch,q)[0][0]
        ds=AS*(u-z[j])@basis0.T
        used=a.ids.split()
        other=~y.id.isin(used).to_numpy()
        near=np.flatnonzero((norm(ds)<16.)&other)
        if not len(near):continue
        known=byid.loc[used].mjd.to_numpy()
        gap=np.min(abs(y.mjd.to_numpy()[near,None]-known),axis=1)
        dist=norm(ds[near,None]-offsets)
        best=dist.argmin(axis=1)
        for k in range(len(near)):
            if dist[k,best[k]]>1.65:continue
            r=y.iloc[near[k]]
            rows.append(dict(trial=i,body=r.id,control=best[k],sep=dist[k,best[k]],gap=gap[k],mjd=r.mjd,V=r.V,dV=abs(r.V-ref.V),r=a.r,H=a.H))
    z=pd.DataFrame(rows,columns=['trial','body','control','sep','gap','mjd','V','dV','r','H'])
    return z
def report(folder):
    b=pd.read_csv(work/'strong.csv').set_index('id')
    groups=[]
    for f in sorted(folder.glob('*/solutions.csv')):
        key=f.parent.name.split('-')[0]
        x=pd.read_csv(f)
        y=pd.read_csv(f.parent.with_suffix('.csv.gz'))
        z=predict_more(f.parent,x,y,b.loc[key])
        z.to_csv(f.parent/'fourth.csv',index=False)
        a=z[(z.dV<1.25)&(z.gap>.5)]
        print(key,'solved',len(x),'4th',len(a[a.control==0]),'offsets',len(a[a.control!=0]),'same night',sum((z.control==0)&(z.gap<=.5)))
        groups.append(a.assign(anchor=key))
    d=pd.concat(groups,ignore_index=True)
    print(d.groupby('control').size().reindex(range(9),fill_value=0).to_list(),flush=True)
    if len(d):print(d[d.control==0].nsmallest(8,'sep').round(4).to_string(index=False))
    return d
if __name__=='__main__':report(work/'arc')
