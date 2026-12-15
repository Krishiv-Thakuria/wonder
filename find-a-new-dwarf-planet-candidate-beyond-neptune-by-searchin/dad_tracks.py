"""Retrieve all slow DAD DR2 tracklets and independently measure their velocities."""
from dad_inventory import query,np,pd,base
from sky import AS,vec,norm,basis,lonlat


def sample():
    sql="""select g.dataset,g.groupid,g.movid,g.nobs,g.rate,g.pa,g.mag,g.mpcid,g.mpcsent,
                 o.expid,o.ra_obs as ra,o.dec_obs as dec,e.mjdobs,e.exptime,e.expname
                 from dad_dr2.movgrp g join dad_dr2.movobs o on g.dataset=o.dataset
                 and g.groupid=o.groupid and g.movid=o.movid
                 join dad_dr2.movexp e on e.dataset=o.dataset and e.expid=o.expid
                 where g.rate<6.0"""
    d=query('slow',sql)
    d['mjd']=d.mjdobs+d.exptime/172800.
    d['key']=d.dataset+'#'+d.groupid.astype(str)+'#'+d.movid
    return d.sort_values(['key','mjd']).reset_index(drop=True)


def tracks(d):
    rows=[]
    for k,u in d.groupby('key',sort=False):
        x=u.iloc[0]
        if len(u)<2 or u.mjd.isna().any() or u.mjd.nunique()!=len(u):continue
        t=u.mjd.values
        dt=(t-t.mean())*24.
        unit=vec(u.ra,u.dec)
        center=unit.mean(axis=0)
        center/=norm(center)
        b=basis(center)
        offset=(unit-center)@b[:2].T*AS
        ab=np.column_stack([np.ones(len(dt)),dt])
        v=np.linalg.lstsq(ab,offset,rcond=None)[0]
        res=norm(offset-ab@v)
        a,c=lonlat(center)
        rows.append(dict(key=k,movid=x.movid,mpcid=x.mpcid,reported=x.mpcsent,nobs=x.nobs,
                     N=len(t),span=np.ptp(dt),V=x.mag,mjd=t.mean(),ra=a,dec=c,rate=x.rate,
                     speed=norm(v[1]),east=v[1,0],north=v[1,1],rms=np.sqrt(np.mean(res**2)),worst=max(res)))
    return pd.DataFrame(rows)


if __name__=='__main__':
    d=sample()
    print('rows',len(d),'groups',d.key.nunique(),'missing times',d.mjd.isna().sum(),flush=True)
    w=tracks(d)
    w.to_csv(base/'tracks.csv',index=False)
    print('tracks',len(w),'multivisit',sum(w.N>2),'mpc id',w.mpcid.notna().sum(),flush=True)
    print(w[['V','span','N','rms','speed','rate']].describe().round(4))
    print('speed discrepancy',abs(w.rate-w.speed).quantile([.1,.5,.9,.99]))
    print(w.nsmallest(6,'V').round(4).to_string(index=False))
