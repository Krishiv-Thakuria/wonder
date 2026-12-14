"""Additional test of the 26-position trajectory in the unfiltered Rubin cones."""
from b1_alerts import centers,path
from b1_archive import model,folder
from sky import vec,norm,AS,basis
from astropy.time import Time
import json,gzip,numpy as np,pandas as pd


def check():
    f=model()
    data=[]
    for a,b in centers:
        p=path(a,b)
        if not p.exists():continue
        with gzip.open(p) as stream:
            q=pd.DataFrame(json.load(stream))
        if not len(q):continue
        q.columns=[k.split(':')[-1] for k in q.columns]
        data.append(q)
    d=pd.concat(data,ignore_index=True).drop_duplicates('diaSourceId').copy()
    d['mjd']=Time(d.midpointMjdTai.values,format='mjd',scale='tai').utc.mjd
    t,i=np.unique(d.mjd.values,return_inverse=True)
    rd,c,_=f.predict(t,'X05')
    u=vec(*rd.T)
    off=AS*np.einsum('nij,nj->ni',basis(u)[i,:2],vec(d.ra,d.dec)-u[i])
    m=c[i]+np.eye(2)*.2**2
    d['miss']=norm(off)
    d['error']=np.sqrt(np.einsum('ni,nij,nj->n',off,np.linalg.inv(m),off))
    d['major']=np.sqrt(np.linalg.eigvalsh(m)[:,1])
    d['mag']=31.4-2.5*np.log10(abs(d.psfFlux))
    q=d.sort_values('error').head(12)
    q.to_csv(folder/'late.csv',index=False)
    print(len(d),'sources',len(t),'epochs',len(set(t.astype(int))),'days')
    print(q[['diaSourceId','mjd','band','mag','ssObjectId','miss','error','major']].round(4).to_string(index=False))


if __name__=='__main__':check()
