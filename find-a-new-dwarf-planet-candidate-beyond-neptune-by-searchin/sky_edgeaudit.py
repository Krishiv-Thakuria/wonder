"""Return to every available individual ZTF coordinate before accepting a third season."""
from sky_jointedges import *
from sky_jointverify import test
from ztf_multi import cache,sql
from season_fifth import predict
def locally():
    f=folder/'associations.csv.gz'
    ids=set()
    for q in folder.glob('*/seeds.csv.gz'):
        v=pd.read_csv(q)
        ids.update(v[v.code=='I41'].id)
    data=[]
    for k in range(len(grid())):
        if stop():return
        q=cache(sql(k))
        if not q.exists():continue
        a=pd.read_csv(q)
        b=a[a.oid.isin(ids)]
        if len(b):data.append(b)
    z=pd.concat(data,ignore_index=True).drop_duplicates(['oid','candid'])
    print('groups',len(ids),'found',z.oid.nunique(),'alerts',len(z),flush=True)
    z.to_csv(f,index=False)
    return z
def screen(z):
    z=z.copy()
    z['V']=z.magpsf+z.fid.map({1:-.43,2:.32,3:.55})
    z=z.sort_values(['oid','mjd']).reset_index(drop=True)
    a=pd.concat([pd.read_csv(f) for f in folder.glob('*/gravity.csv')],ignore_index=True)
    q=a[(a.q>9.)&(a.e<1)&(a.rms<.36)&(a.I41worst.fillna(9)>1.7)&(a.Q55worst.fillna(9)>1.7)].copy()
    v=pd.concat([pd.read_csv(f) for f in folder.glob('*/seeds.csv.gz')]).drop_duplicates('id').set_index('id')
    d=q.ids.str.split().explode().rename('id').reset_index().rename(columns={'index':'h'})
    d=d.join(v,on='id')
    y=d[d.code=='I41'].merge(z[['oid','ra','dec','mjd','V','isdiffpos','candid']],left_on='id',right_on='oid',how='left',suffixes=('0',''))
    # The broker may report one detection under two different associations.
    # Keep both associations but never treat one exposure as two observations.
    repeated=y.duplicated(['h','mjd'],keep=False)|y.duplicated(['h','candid'],keep=False)
    lost=y.loc[y.mjd.isna()|repeated,'h'].unique()
    print('distinct alerts',z.candid.nunique(),'repeated exposure in',y.loc[repeated,'h'].nunique(),'trials',flush=True)
    y=y[~y.h.isin(lost)].copy()
    if not len(y):return
    # Short-time differential motion for each alert relative to its group
    # suppresses the error of a two-body approximation over the full arc.
    j=q.loc[y.h]
    t=y[['mjd0','mjd']].to_numpy().ravel()
    o=observer(t,'I41').reshape(-1,2,3)
    u=predict(j[statecols].to_numpy(),tdb(t).reshape(-1,2)-j.epoch.to_numpy()[:,None],o)[0]
    y['err']=norm((u[:,1]-u[:,0])-(vec(y.ra,y.dec)-vec(y.ra0,y.dec0)))*AS
    t=pd.concat([d[d.code==site][['h','V']],y[['h','V']]])
    b=t.groupby('h').V
    q['spread']=b.max()-b.min()
    q['gap']=y.groupby('h').err.max()
    q['pos']=y.groupby('h').isdiffpos.min()
    h=q[(q.gap<.92)&(q.spread<1.4)&(q.pos>0)]
    print('total',len(a),'quality',len(q),'missing',len(lost),'consistent',len(h),flush=True)
    h=h.sort_values('rms')
    h.to_csv(folder/'consistent.csv',index=False)
    print(h[['tile','row','q','H','rms','spread','gap','ids']].head(7).round(3).to_string(index=False),flush=True)
    solved=[]
    for _,r in h.iterrows():
        if stop():break
        try:m=test(r,v,z)
        except (ValueError,np.linalg.LinAlgError):continue
        solved.append(dict(tile=r.tile,row=r.row,ids=r.ids,**m))
    if solved:
        x=pd.DataFrame(solved)
        x.to_csv(folder/'verified.csv',index=False)
        a=x[(x.e<1)&(x.q>10)&(x.rms<.34)&(x.maxerr<.73)]
        print('passed',len(a),flush=True)
        print(a.nsmallest(8,'rms')[['tile','row','n','rms','q','H','r','ids']].round(4).to_string(index=False),flush=True)
if __name__=='__main__':screen(locally())
