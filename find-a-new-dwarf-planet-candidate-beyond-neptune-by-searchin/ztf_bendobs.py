"""Break three-night links into actual individual ZTF alerts."""
from ztf_bendfit import *
from ztf_catalog import fetch,cols as names,path as filepath
from orbit import Fit
import ztf_multi as zm
import re
def obtain(chosen):
    d,h=records()
    ids=np.unique(h.loc[chosen,['i','j','k']].values)
    u=d.loc[ids]
    found=[]
    for i,t in u.groupby('tile'):
        if not filepath(zm.sql(i)).exists():continue
        v=zm.alerts(i)
        found.append(v[v.oid.isin(t.id)])
    b=pd.concat(found,ignore_index=True)
    missing=sorted(set(u.id)-set(b.oid))
    print('groups',len(ids),'local',len(b),'missing',len(missing),flush=True)
    if missing:
        for j in range(0,len(missing),70):
            if (ROOT/'halt').exists() or (home/'stop').exists():return
            group=missing[j:j+70]
            assert all(re.fullmatch('ZTF[0-9]{2}[a-z]+',q) for q in group)
            where=','.join("'"+q+"'" for q in group)
            sql='SELECT '+names+' FROM ztf.detection AS d WHERE d.oid IN ('+where+')'
            live=not filepath(sql).exists()
            v=fetch(sql)
            found.append(v)
            if live and j+70<len(missing):time.sleep(73)
    data=pd.concat(found,ignore_index=True).drop_duplicates(['oid','candid']).sort_values('mjd')
    data['V']=data.magpsf+data.fid.map({1:-.43,2:.32,3:.55})
    data.to_csv(home/'alerts.csv',index=False)
    print('alerts',len(data),data.oid.nunique(),'unique',data.candid.nunique(),flush=True)
    return data
def fitall(a,h,b,d):
    rows=[]
    for _,r in a.iterrows():
        ids=d.loc[h.loc[r.trial,['i','j','k']].to_numpy(int)].id
        part=b[b.oid.isin(ids)]
        if part.oid.nunique()!=3:continue
        x=part.drop_duplicates('candid').sort_values('mjd')
        if len(x)<6:continue
        state=r[cols].to_numpy(float)
        m=Fit(x.mjd,'I41',x.ra,x.dec,.205,epoch=r.epoch)
        try:
            f=m.solve(state)
            e=elements(f.state)
            rows.append(dict(trial=int(r.trial),tile=int(r.tile),ids=' '.join(ids),n=len(x),dV=np.ptp(x.V),V=x.V.median(),
                  rms=f.rms,worst=max(norm(f.res)),epoch=f.epoch,**dict(zip(cols,f.state)),**e))
        except (ValueError,np.linalg.LinAlgError):pass
    z=pd.DataFrame(rows)
    print('fits',len(z),'elliptic',sum(z.e<1),'rms<.4',sum(z.rms<.4),flush=True)
    print(z.nsmallest(12,'rms')[['trial','n','V','dV','rms','worst','r','q','e','inc']].round(3).to_string(index=False))
    return z
if __name__=='__main__':
    a=pd.read_csv(home/'fit.csv')
    d,h=records()
    v=a[a.rms<.55]
    b=obtain(v.trial)
    if b is not None:fitall(v,h,b,d).to_csv(home/'full.csv',index=False)
