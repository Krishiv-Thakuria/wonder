"""Validate later Rubin detections using independent older DECam positions."""
from rubin_prior import *
from astropy.time import Time
from sky import dtype

def all_seven(save=False):
    targets=set(sources()[0].designation)
    tested=[]
    for i,k in groups+known:
        old,new,b=load(i,k,'',False)
        label=b['name']
        prior,a=reference(label) if label in targets else ([],[])
        if not len(prior):continue
        x=to_obs(old)
        z=ground(prior)
        f=solve(x,b[cols].values.astype(float),b.epoch)
        g=solve(np.r_[x,z],f.state,f.epoch)
        miss,sig=offsets(g,to_obs(new))
        extra=~new.measurement_id.isin(a.diaSourceId)
        d=new[['measurement_id','utc','ra','dec','V']].copy()
        d['name']=label
        d['absent']=extra
        d['miss'],d['sigma']=miss,sig
        tested.append(d)
        print(label,'DECam',len(z),'joint rms',round(g.rms,3),'test',len(d),'other',sum(extra),'max',round(max(miss),3),flush=True)
    a=pd.concat(tested,ignore_index=True)
    print('total',len(a),'dates by object',len(a.groupby(['name',a.utc.astype(int)])),
          'in other sample',sum(~a.absent),'absent',sum(a.absent),'max',a.miss.max(),
          'max other',a[a.absent].miss.max(),'RMS',np.mean(a.miss**2)**.5,flush=True)
    path=saved/'prior-rubin-test.csv'
    if save:a.to_csv(path,index=False)
    else:
        b=pd.read_csv(path)
        assert all(a.measurement_id==b.measurement_id) and np.allclose(a.miss,b.miss,atol=.001)
    return a

def follow(save=False):
    r=pd.read_csv(saved/'NK190-state.csv').iloc[0]
    d=pd.read_csv(saved/'NK190-years.csv')
    obs=np.zeros(len(d),dtype=dtype)
    for k in ['mjd','ra','dec']:obs[k]=d[k]
    obs['code']=d.site.to_numpy('S3')
    g=solve(obs,r[cols].to_numpy(float),r.epoch)
    path=saved/'NK190-future-cones.csv'
    if save:
        now=cached('2025 NK190')
        old=pd.read_csv(saved/'NK190-cones.csv')
        z=now[~now.exposure.isin(old.exposure)].copy()
        z.to_csv(path,index=False)
    a=pd.read_csv(path)
    a['miss'],a['sigma']=offsets(g,ground(a))
    print('extra results',len(a),a.mid.astype(int).nunique(),'nights',flush=True)
    q=a[a.miss<.6].copy()
    print(q[['expnum','mid','mag_auto','magerr_auto','flags','filter','miss','sigma']].round(4).to_string(index=False))
    print('nearest other',a[a.miss>=.6].miss.min())
    assert q.expnum.is_unique and not set(q.mid.astype(int))&set(d.mjd.astype(int))
    ext=np.r_[obs,ground(q)]
    joint=solve(ext,g.state,g.epoch)
    print('combined',len(ext),'arc',np.ptp(ext['mjd']),'rms',joint.rms,'max',max(norm(joint.res)),elements(joint.state))
    print('prediction errors by calendar year')
    yrs=np.array([u.year for u in Time(ext['mjd'],format='mjd').datetime])
    for yr in sorted(set(yrs)):
        use=yrs==yr
        f=solve(ext[~use],joint.state,joint.epoch)
        e,sig=offsets(f,ext[use])
        print(yr,sum(use),'max',round(max(e),4),'rms',round(np.mean(e**2)**.5,4))
    if save:
        q.to_csv(saved/'NK190-future.csv',index=False)
        pd.DataFrame([dict(epoch=joint.epoch,**dict(zip(cols,joint.state)))]).to_csv(saved/'NK190-extended.csv',index=False)
        pd.DataFrame(joint.cov,columns=cols).to_csv(saved/'NK190-extended-cov.csv',index=False)
    else:
        b=pd.read_csv(saved/'NK190-future.csv')
        assert np.allclose(b.miss,q.miss,atol=.0001)
    return joint

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    all_seven(a.freeze)
    follow(a.freeze)
