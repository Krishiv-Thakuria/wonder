"""Identify earlier and later DECam images close to the frozen B1 prediction."""
import requests,json,time,re
from astropy.time import Time
from orbit import Fit
from b1_orbit import folder
from sky import vec,norm,AS
import numpy as np,pandas as pd


def model():
    s=json.load(open('measurements/b1_state.json'))
    f=Fit([s['epoch']],'500',[0.],[0.],.20,epoch=s['epoch'],limits=(54500.,62500.))
    f.state=np.array(s['state'])
    f.cov=np.array(s['cov'])
    return f


def catalog(i,bounds):
    target=folder/f'archive{i}.json'
    if not target.exists():
        fields=['ra_center','dec_center','dateobs_center','exposure','ifilter','archive_filename',
                'md5sum','proposal','instrument']
        a,b,c,d=bounds
        query=[['instrument','decam'],['proc_type','instcal'],['prod_type','image'],
               ['ra_center',a,b],['dec_center',c,d],['exposure',25,1800]]
        r=requests.post('https://astroarchive.noirlab.edu/api/adv_search/find/',params={'limit':45000},
                json={'outfields':fields,'search':query},timeout=180)
        r.raise_for_status()
        rows=r.json()
        if not isinstance(rows,list) or len(rows)>=45000:raise ValueError('check archive result length')
        target.write_bytes(r.content)
        print('archive block',i,len(rows),flush=True)
        time.sleep(12)
    return pd.DataFrame(json.loads(target.read_text())[1:])


def available():
    folder.mkdir(exist_ok=True,parents=True)
    f=model()
    tables=[]
    for i,b in enumerate([(345.,354.,-10.,-3.),(353.,360.,-5.,2.5),(0.,5.,-2.,5.)]):
        tables.append(catalog(i,b))
    d=pd.concat(tables,ignore_index=True)
    d['id']=d.archive_filename.str.split('/').str[-1]
    d=d[d.id.str.fullmatch(r'c4d_[A-Za-z0-9_]+\.fits\.fz')&d.md5sum.str.fullmatch('[a-f0-9]{32}')]
    d=d.drop_duplicates('dateobs_center').reset_index(drop=True)
    d['mjd']=Time(d.dateobs_center.str.rstrip('Z').tolist(),format='isot').mjd
    d=d[(d.mjd<58600)|(d.mjd>59650)].copy()
    d['band']=d.ifilter.str.split(' ').str[0]
    pred,c,_=f.predict(d.mjd.values,'W84')
    d['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    d['pred_ra'],d['pred_dec']=pred.T
    d['off']=norm(vec(*pred.T)-vec(d.ra_center,d.dec_center))*AS/3600
    d=d[d.off<1.12].sort_values('mjd')
    d.to_csv(folder/'archive.csv',index=False)
    print('available',len(d))
    print(d.groupby([d.mjd.astype(int),'band']).exposure.agg(['size','sum']).sort_values('sum',ascending=False).head(18))


if __name__=='__main__':available()
