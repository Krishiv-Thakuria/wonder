"""Cross-identify DAD tracklets with previously reported DECam measurements."""
import json,hashlib,re,time
from conventions import fetch
from dad_tracks import base,sample,pd,np
from sky import AS,vec,norm
from astropy.time import Time
from pathlib import Path
from scipy.spatial import cKDTree


def observations():
    files=json.loads(Path('measurements/dad-gct-files.json').read_text())
    result=[]
    for name,digest in files.items():
        assert re.fullmatch(r'[a-zA-Z0-9_-]+\.psv',name)
        data=fetch(name).read_bytes()
        assert hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==digest
        for line in data.decode().splitlines():
            col=[v.strip() for v in line.split('|')]
            if 'W84' not in col:continue
            i=col.index('W84')
            if i+3>=len(col):continue
            ids=[v for v in col[:i] if re.fullmatch('GCT[0-9]+',v)]
            if not ids:continue
            result.append((ids[0],col[i+1],float(col[i+2]),float(col[i+3])))
    d=pd.DataFrame(result,columns=['name','date','ra','dec']).drop_duplicates().reset_index(drop=True)
    d['mjd']=Time(d.date.tolist(),format='isot',scale='utc').mjd
    d.to_csv(base/'reported.csv',index=False)
    print('published W84 measurements',len(d),'objects',d.name.nunique(),flush=True)
    return d


def cross(d,p):
    sky=vec(p.ra,p.dec)
    u=vec(d.ra,d.dec)
    links=cKDTree(sky).query_ball_point(u,2/AS)
    data=[]
    for j,ids in enumerate(links):
        for k in ids:
            dt=(d.mjd.iloc[j]-p.mjd.iloc[k])*86400
            if abs(dt)>10:continue
            data.append(dict(id=d.id.iloc[j],name=p.name.iloc[k],date=p.date.iloc[k],
                         dt=dt,sep=AS*norm(sky[k]-u[j]),ra0=p.ra.iloc[k],dec0=p.dec.iloc[k]))
    if not data:return pd.DataFrame()
    return pd.DataFrame(data).sort_values('sep').drop_duplicates('id')


if __name__=='__main__':
    p=observations()
    d=sample()
    d['id']=d.movid+'-'+d.expid.astype(str)
    m=cross(d,p)
    print('matched',len(m),'measurements',m.name.nunique(),'published objects')
    a=d.merge(m,on='id')
    a.to_csv(base/'coincidences.csv',index=False)
    print('tracklets',a.key.nunique(),'two or more',sum(a.groupby('key').size()>1))
    print(a.groupby(['movid','name']).sep.agg(['size','max']).sort_values('size',ascending=False).head(12))
