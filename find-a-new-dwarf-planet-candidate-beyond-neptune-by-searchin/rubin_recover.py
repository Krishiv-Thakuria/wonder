"""Fit each potential earlier detection separately and predict all of the others."""
from rubin_faint import *
from dad_validate import Rapid,matrices
from sky import elements,AS,norm
from rubin_stream import select

def initial(holdout=False):
    from rubin_return import query_epoch
    chunks=[query_epoch(i,lo,hi) for i in range(9) for lo,hi in [(61020.,61047.),(61047.,61089.)]]
    if holdout:chunks.append(query_epoch(0,61089.,61141.))
    return pd.concat(chunks,ignore_index=True).drop_duplicates('measurement_id').sort_values('utc').reset_index(drop=True)

def pool():
    entries=[initial()]
    for f in sorted(area.glob('patch-*.csv.gz')):
        entries.append(pd.read_csv(f))
    h=pd.concat(entries,ignore_index=True).drop_duplicates('measurement_id')
    v=h[(h.utc<61250)&h.V.between(22.5,25.5)&(abs(h.templateflux.fillna(0))<1.25*h.psfflux)]
    d=select(v)
    print('earlier',len(h),'low template',len(v),'isolated',len(d),flush=True)
    return d

def available_obs(d,a,st):
    # Match to a coarse orbit grid at the central visit, inflated for
    # the time span within each night. The full fit uses exact epochs.
    t=tdb(d.utc.values)
    o=observer(d.utc.to_numpy(),'X05')
    u=vec(d.ra,d.dec)
    choices=[]
    for day,idx in d.groupby(d.utc.astype(int)).indices.items():
        j=idx[len(idx)//2]
        z=predict(st,t[j:j+1]-a.epoch,o[j:j+1])[0][:,0]
        gap,k=cKDTree(z).query(u[idx])
        good=gap*AS<225.
        choices.extend(zip(idx[good],k[good]))
    return choices

def test(itf=False):
    m=dataset()
    a,st=states(m)
    if itf:
        hit=pd.read_csv(area/'possible.csv')
        d=hit.assign(utc=hit.mjd,measurement_id=hit.index,V=hit.mag)
        st=hit[cols].values.copy()
        ix=list(zip(d.index,d.index))
    else:
        d=pool()
        d['code']='X05'
        ix=available_obs(d,a,st)
    print('choices',len(ix),'itf',itf,flush=True)
    z=pd.concat([m.assign(code='X05'),d],ignore_index=True)
    z['mjd']=z.utc
    mat,wt=matrices(z)
    fast=Rapid(9.,'decitf' if itf else 'decpos')
    base=list(range(len(m)))
    ids=[*base,0]
    hits=[]
    for q,(i,j) in enumerate(ix):
        if q%500==0:
            if (ROOT/'halt').exists() or (area/'stop').exists():return
            print('fitted',q,'passed',len(hits),flush=True)
        ids[-1]=i+len(m)
        try:
            s,err=fast.fit(np.ascontiguousarray(st[j]),a.epoch,mat[ids],len(ids),wt[ids])
            if np.mean(err*err)>.19**2 or max(err)>.57:continue
            e=elements(s)
        except (ValueError,np.linalg.LinAlgError):continue
        if e['a']<=0 or e['r']<27. or e['q']<7:continue
        hits.append(dict(row=i,measurement=d.measurement_id.iloc[i],t=d.utc.iloc[i],rms=np.mean(err**2)**.5,peak=max(err),epoch=a.epoch,
            H=m.V.median()-10*np.log10(e['r']),**e,**dict(zip(cols,s))))
    print('passed',len(hits),flush=True)
    if not hits:return
    h=pd.DataFrame(hits)
    # Test whether a fitted orbit predicts independent earlier visits.
    t,inv=np.unique(d.utc.to_numpy(),return_inverse=True)
    tau=tdb(t)
    code=d.code.to_numpy()[np.unique(d.utc.to_numpy(),return_index=True)[1]]
    o=observer(t,code.astype('S3'))
    sky=vec(d.ra,d.dec)
    near=[]
    for j,r in h.iterrows():
        st=r[cols].to_numpy(float)
        p=predict(st[None,:],tau-a.epoch,o)[0][0]
        dist=AS*norm(sky-p[inv])
        delta=abs(d.utc.values-r.t)
        h.loc[j,'night']=sum((dist<.7)&(delta>.00015))
        h.loc[j,'other']=sum((dist<1.1)&(delta>.50))
        h.loc[j,'min']=np.min(np.where(delta>.5,dist,np.inf))
        i=np.flatnonzero((dist<1.1)&(delta>.00015))
        if len(i):near.append(d.iloc[i].assign(seed=j,sep=dist[i]))
    tag='olditf' if itf else 'oldalert'
    h.to_csv(area/f'{tag}-orbits.csv',index=False)
    d.iloc[h.row].reset_index(drop=True).to_csv(area/f'{tag}-seeds.csv',index=False)
    print(h.sort_values(['other','night','rms'],ascending=[False,False,True])[['row','t','rms','peak','r','q','H','night','other','min']].head(12).round(3).to_string(index=False),flush=True)
    if near:pd.concat(near,ignore_index=True).to_csv(area/f'{tag}-others.csv',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--itf',action='store_true')
    test(p.parse_args().itf)
