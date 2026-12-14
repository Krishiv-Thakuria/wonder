"""Search CFHT and DECam archives along the provisional 2013–14 trajectory."""
import json
import numpy as np,pandas as pd,requests
from second import folder,link
from second_stack import mode
from cfht import host
from sky import DATA,norm,AS,vec,basis,tdb,observer,C,lonlat,unit
from astropy.time import Time

def fields(code):
    if code=='T14':
        dest=folder/'cadc.csv'
        if not dest.exists():
            q="""SELECT TOP 90000 p.productID,o.collection,o.instrument_name,p.time_bounds_lower,p.time_exposure,p.energy_bandpassName,COORD1(CENTROID(p.position_bounds)) AS ra,COORD2(CENTROID(p.position_bounds)) AS dec
            FROM caom2.Observation o JOIN caom2.Plane p ON o.obsID=p.obsID
            WHERE o.collection='CFHT' AND o.instrument_name='MegaPrime' AND p.productID LIKE '%p' AND INTERSECTS(CIRCLE('ICRS',162,-1,16.5),p.position_bounds)=1 AND p.time_bounds_lower BETWEEN 52700 AND 61390 AND p.time_exposure>=20"""
            r=requests.get(host+'/argus/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=240)
            r.raise_for_status()
            if 'productID,' not in r.text[:100]:raise ValueError(r.text[:200])
            dest.write_bytes(r.content)
        d=pd.read_csv(dest)
        d['mjd']=d.time_bounds_lower+d.time_exposure/172800
        return d.rename(columns={'time_exposure':'exposure','energy_bandpassName':'band','productID':'id'})
    dest=folder/'decam.json'
    if not dest.exists():
        url='https://astroarchive.noirlab.edu/api/adv_search/find/'
        data={'outfields':['ra_center','dec_center','dateobs_center','exposure','ifilter','archive_filename','md5sum','proposal','instrument'],
              'search':[['instrument','decam'],['proc_type','instcal'],['prod_type','image'],['ra_center',164,170],['dec_center',-6,-1],['dateobs_center','2019-02-26','2019-02-28'],['exposure',20,1800]]}
        r=requests.post(url,params={'limit':50000},json=data,timeout=240)
        r.raise_for_status()
        dest.write_bytes(r.content)
    d=pd.DataFrame(json.load(open(dest))[1:])
    if not len(d):raise ValueError('empty DECam response')
    d['mjd']=Time(d.dateobs_center.str.rstrip('Z').tolist(),format='isot').mjd
    d['id']=d.archive_filename.str.split('/').str[-1]
    d['band']=d.ifilter.str.split(' ').str[0]
    return d.rename(columns={'ra_center':'ra','dec_center':'dec'})

def search(code):
    d=fields(code)
    f,a=link()
    s=mode(f)
    f.state=f.state-1.12*s
    # Conditional covariance for scheduling, including residual 0.01 sigma
    # uncertainty along the axis as a sensitivity scenario.
    f.cov-=.9999*np.outer(s,s)
    coords,cov,_=f.predict(d.mjd.values,code)
    d['pred_ra'],d['pred_dec']=coords.T
    d['sigmax']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    d['dist']=norm(vec(d.ra.values,d.dec.values)-vec(*coords.T))*AS/3600
    sub=d[d.dist<(.81 if code=='T14' else 1.12)].sort_values('mjd')
    sub.to_csv(folder/(code+'.csv'),index=False)
    print(code,len(d),len(sub))
    print(sub.drop_duplicates('mjd')[['id','mjd','dist','sigmax','exposure','band']].round(4).to_string(index=False)[:2600])
def cadc_chips():
    from cfht import fetch
    from astropy.io import fits
    from astropy.wcs import WCS
    d=pd.read_csv(folder/'T14.csv')
    for row in d.itertuples():
        # Square half width of the old MegaCam focal plane is roughly 0.5 degrees.
        if abs(row.ra-row.pred_ra)>.58 or abs(row.dec-row.pred_dec)>.58:continue
        try:
            p=fetch(int(row.id[:-1]),(row.pred_ra,row.pred_dec),.052)
        except requests.RequestException as err:
            print(row.id,str(err)[:110])
            continue
        with fits.open(p) as file:
            for h in file:
                if h.data is None:continue
                x,y=WCS(h.header,naxis=2).all_world2pix([[row.pred_ra,row.pred_dec]],0,quiet=True)[0]
                print(row.id,h.name,h.shape,x,y,flush=True)
if __name__=='__main__':
    search('T14')
    cadc_chips()
    try:search('W84')
    except (requests.RequestException,ValueError) as err:
        print('W84 unavailable',str(err)[:160])
