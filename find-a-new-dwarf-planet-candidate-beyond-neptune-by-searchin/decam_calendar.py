"""Use each second-season observation once to predict a different night."""
from decam_long import *
def forecast(y,key,ex):
    z=pd.read_csv(home/f'{key}-fit.csv')
    a=z[(z.rms<.31)&(z.rel<1)].copy()
    if not len(a):return
    a['trial']=a.index
    st=a[cols].to_numpy()
    epoch=a.epoch.iloc[0]
    fields=[]
    for tag,path,p in likely(st,epoch,ex):
        if (ROOT/'halt').exists() or (place/'stop').exists():return
        x=collect([(tag,path,p)],ex)
        x=x[(abs(x.V-y.V.median())<1.45)&(np.min(abs(x.mjd.to_numpy()[:,None]-y.mjd.to_numpy()),axis=1)>.49)]
        if len(x):fields.append(x)
    d=pd.concat(fields,ignore_index=True).drop_duplicates('id').sort_values('mjd').reset_index(drop=True)
    v=vec(d.ra,d.dec)
    t,j=np.unique(d.mjd.to_numpy(),return_inverse=True)
    o=observer(t,'W84')
    result=[]
    count=0
    for start in range(0,len(t),24):
        if (ROOT/'halt').exists() or (place/'stop').exists():return
        ix=np.arange(start,min(start+24,len(t)))
        pred=predict(st,tdb(t[ix])-epoch,o[ix])[0]
        for i,k in enumerate(ix):
            ok=np.flatnonzero(abs(a.mjd.values-t[k])>.5)
            indices=np.flatnonzero(j==k)
            if not len(ok):continue
            count+=len(ok)
            xp=pred[ok,i,:]
            p=cKDTree(xp).sparse_distance_matrix(cKDTree(v[indices]),34/AS,output_type='coo_matrix')
            if p.nnz==0:continue
            dx=AS*np.einsum('nij,nj->ni',basis(xp[p.row])[:,:2],v[indices[p.col]]-xp[p.row])
            gap=norm(dx[:,None,:]-offsets)
            col=gap.argmin(axis=1)
            h=d.iloc[indices[p.col]].copy()
            h['trial']=a.trial.values[ok[p.row]]
            h['miss']=gap.min(axis=1)
            h['control']=col
            h['dt']=abs(t[k]-a.mjd.values[ok[p.row]])
            h['separate']=np.minimum(h.dt,np.min(abs(t[k]-y.mjd.to_numpy())))>136
            result.append(h)
    print(key,'hypotheses',len(a),'rows',len(d),'predictions',count,flush=True)
    if not result:return
    b=pd.concat(result,ignore_index=True)
    b.to_csv(home/f'{key}-test.csv',index=False)
    for radius in [1,3,8]:
        q=b[b.miss<radius]
        print(key,'inside',radius,'all',q.groupby('control').size().reindex(range(9),fill_value=0).to_list(),'separate',q[q.separate].groupby('control').size().reindex(range(9),fill_value=0).to_list(),flush=True)
    u=b[b.control==0].nsmallest(5,'miss')
    if len(u):print(u[['trial','id','mjd','V','miss','dt']].round(4).to_string(index=False))
if __name__=='__main__':
    ex=all_visits()
    for k,y in cases():forecast(y,k,ex)
