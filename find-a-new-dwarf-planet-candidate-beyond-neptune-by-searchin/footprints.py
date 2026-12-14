"""Search archival footprints near the fitted path."""
from sky import DATA
from cfht import host
import requests
def cadc():
    q="""SELECT TOP 80000 p.productID,o.collection,o.instrument_name,p.time_bounds_lower,p.time_exposure,p.energy_bandpassName,COORD1(CENTROID(p.position_bounds)) AS ra,COORD2(CENTROID(p.position_bounds)) AS dec
    FROM caom2.Observation o JOIN caom2.Plane p ON o.obsID=p.obsID
    WHERE o.collection='CFHT' AND p.productID LIKE '%p' AND INTERSECTS(CIRCLE('ICRS',242,-8,10.5),p.position_bounds)=1 AND p.time_bounds_lower BETWEEN 52700 AND 61390 AND p.time_exposure>=15"""
    r=requests.get(host+'/argus/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=180)
    print(r.status_code,len(r.content),r.text[:380],flush=True)
    if 'productID,' in r.text[:100]: (DATA/'cadc.csv').write_bytes(r.content)
def decam():
    url='https://astroarchive.noirlab.edu/api/adv_search/find/'
    data={'outfields':['ra_center','dec_center','dateobs_center','exposure','ifilter','archive_filename','md5sum','proposal','instrument'],
          'search':[['instrument','decam'],['proc_type','instcal'],['prod_type','image'],['ra_center',236,253],['dec_center',-19,-3],['exposure',20,1800]]}
    r=requests.post(url,params={'limit':50000},json=data,timeout=160)
    print(r.status_code,len(r.content),r.text[:400],flush=True)
    if r.ok: (DATA/'decam.json').write_bytes(r.content)

def find(solution=None,folder=DATA):
    from orbit import Gravity
    from sky import AS,vec,tdb,observer,C,norm,lonlat,basis
    from astropy.time import Time
    import json,numpy as np,pandas as pd
    st=np.load(solution if solution is not None else DATA/'joint.npz')
    at=Gravity(52000,62000).integrate(st['state'],float(st['epoch']) if solution is not None else 60860.,52000,62000,True)
    for instrument in ['T14','W84']:
        if instrument=='T14':
            d=pd.read_csv(DATA/'cadc.csv')
            d=d[d.instrument_name=='MegaPrime'].copy()
            d['mjd']=d.time_bounds_lower+d.time_exposure/172800
            d=d.rename(columns={'time_exposure':'exposure','energy_bandpassName':'band','productID':'id'})
        else:
            d=pd.DataFrame(json.load(open(DATA/'decam.json'))[1:])
            d['mjd']=Time(d.dateobs_center.str.rstrip('Z').tolist(),format='isot').mjd
            d['id']=d.archive_filename.str.split('/').str[-1]
            d['band']=d.ifilter.str.split(' ').str[0]
            d=d.rename(columns={'ra_center':'ra','dec_center':'dec'})
        t=tdb(d.mjd.values)
        o=observer(d.mjd.values,instrument)
        te=t
        for _ in range(4):
            y=at(te)
            v=y[:,:3]-o
            te=t-norm(v)/C
        d['pred_ra'],d['pred_dec']=lonlat(v)
        dist=norm(vec(d.ra.values,d.dec.values)-v/norm(v)[:,None])*AS/3600
        d['dist']=dist
        d['sigmax']=np.sqrt(np.linalg.eigvalsh((M:=basis(v/norm(v)[:,None])[:,:2]@y[:,6:].reshape(-1,6,6)[:,:3]*AS/norm(v)[:,None,None])@st['cov']@M.swapaxes(1,2))[:,1])
        sub=d[dist<(.84 if instrument=='T14' else 1.22)].sort_values('mjd')
        print(instrument,len(d),len(sub))
        print(sub[['id','mjd','pred_ra','pred_dec','dist','sigmax','exposure','band']].round(5).to_string(index=False)[:2700])
        sub.to_csv(folder/f'{instrument}.csv',index=False)

if __name__=='__main__':
    if not (DATA/'cadc.csv').exists(): cadc()
    if not (DATA/'decam.json').exists(): decam()
    find()
