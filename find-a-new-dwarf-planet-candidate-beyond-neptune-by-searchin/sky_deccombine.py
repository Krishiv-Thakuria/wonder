"""Restore constituent measurements for each fourth SkyMapper night, with gravity."""
from sky_decforecast import *
from decam_gravity import hold
from sky_drift import sql
from sky_driftfit import measure

def collect():
    files=list(dest.glob('[0-9]*.csv'))
    h=pd.concat([pd.read_csv(f).assign(tile=int(f.stem)) for f in sorted(files)],ignore_index=True)
    h=h.drop_duplicates(['trial','object_id','control'])
    print('visits',h.groupby('control').size().reindex(range(9),fill_value=0).tolist())
    return h

def obtain(h):
    ids=h.loc[h.control==0,['object_id']].drop_duplicates().sort_values('object_id')
    if stop() or not len(ids):return
    if len(ids)>100:raise ValueError('batch required')
    z=get(sql(ids),1200)
    print(len(ids),'requested',z.object_id.nunique(),'returned',len(z),'exposures',flush=True)
    z.to_csv(dest/'frames.csv',index=False)

def model(x,r,g):
    sig=x.origin.map(dict(NSC=.17,Rubin=.10,ZTF=.205,ITF=.20,SkyMapper=.24)).to_numpy()
    if 'sigmaQ' in x:sig=np.maximum(sig,x.sigmaQ.fillna(0.).to_numpy())
    f=Fit(x.mjd,x.code.to_numpy(),x.ra,x.dec,sig,epoch=r.epoch)
    f.g=g
    return f.solve(r[cols].to_numpy(float))

def test(h,seeds,raw,d):
    g=Gravity(48900.,62000.)
    results=[]
    for row in h[h.control==0].itertuples():
        if stop():return
        a=seeds.loc[row.trial]
        ids=list(map(int,a.ids.split()))
        x=raw[raw.uid.isin(ids)].drop_duplicates(['code','source']).copy()
        if set(x.uid)!=set(ids):print('incomplete input',row.trial);continue
        b=d[d.object_id==row.object_id]
        y=b.assign(uid=-1,origin='SkyMapper',source=b.image_id.astype(str),name=row.id,code=site)[raw.columns]
        if not len(y):continue
        y=y.assign(sigmaQ=b.sig.to_numpy())
        q=pd.concat([x,y],ignore_index=True).sort_values('mjd')
        if q.duplicated(['mjd','code']).any():continue
        try:
            f=model(x,a,g)
            gap,sigma=hold(f,y)
            r=a.copy()
            r[cols]=f.state
            m=model(q,r,g)
        except (ValueError,np.linalg.LinAlgError):continue
        e=elements(m.state)
        p=chi2.sf(m.chi2,2*len(q)-6)
        H=q.V.median()-5*np.log10(e['r']*norm(m.state[:3]-m.obs).mean())
        s=dict(trial=row.trial,id=row.id,n=len(q),source=a.codes,distinct=q.mjd.astype(int).nunique(),miss=gap,sigma=sigma,initial=f.rms,
               rms=m.rms,worst=max(norm(m.res)),p=p,dV=np.ptp(q.V.to_numpy()),H=H,epoch=m.epoch,**e,**dict(zip(cols,m.state)))
        print(row.trial,row.id,a.codes,np.round([gap,f.rms,m.rms,s['worst'],e['q'],e['e'],H,p,s['dV']],4),flush=True)
        results.append(s)
    if results:return pd.DataFrame(results)

def run(lookup=False):
    h=collect()
    if lookup:obtain(h)
    b=measure(pd.read_csv(dest/'frames.csv'))
    a=pd.read_csv(out/'seeds.csv.gz')
    x=pd.read_csv(out/'measurements.csv',dtype={'code':str,'source':str})
    d=test(h,a,x,b)
    if d is not None:d.to_csv(dest/'gravity.csv',index=False)

if __name__=='__main__':run(True)
