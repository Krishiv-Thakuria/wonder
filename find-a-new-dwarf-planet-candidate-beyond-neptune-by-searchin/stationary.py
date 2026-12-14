"""Compare old station 645 positions against two independent later catalogs."""
from survivor_ps1 import targets
from survivors import candidate
from sky import DATA,AS,vec,lonlat,norm
from pixels import project,gaia_xy
from gaia import fetch_gaia
from known import Catalog,intersections
import numpy as np,pandas as pd,time,requests

def catalog(seed,rd):
    p=DATA/('old-%s.csv'%seed)
    if not p.exists():
        url='https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv'
        q=dict(ra=rd[0],dec=rd[1],radius=.003,
               columns='[raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,rMeanKronMag]')
        q['nDetections.gte']=3
        r=requests.get(url,params=q,timeout=120)
        r.raise_for_status()
        if 'raMean' not in r.text[:350]:raise ValueError(r.text[:120])
        p.write_bytes(r.content)
        time.sleep(4)
    s=pd.read_csv(p)
    if len(s):
        s['offset']=norm(project(s[['raMean','decMean']].values,rd))
        print(s.nsmallest(3,'offset').round(4).to_string(index=False),flush=True)
    else:print('no PS1 catalog match',flush=True)

def run():
    cat=Catalog()
    for tag,seed in targets:
        g,x,st=candidate(tag,seed)
        r=x[x['code']==b'645']
        rd=lonlat(vec(r['ra'],r['dec']).mean(axis=0))
        print('seed',seed,'645 midpoint',rd,flush=True)
        try:catalog(seed,rd)
        except Exception as err:print('PS1 request failed',repr(err)[:110],flush=True)
        try:
            stars=fetch_gaia(*rd,.012)
            if len(stars):
                loc=gaia_xy(stars,r['mjd'].mean(),rd)
                stars['offset']=norm(loc)
                print('Gaia',stars.nsmallest(2,'offset')[['source_id','phot_g_mean_mag','pmra','pmdec','ruwe','offset']].round(3).to_string(index=False))
            else:print('no Gaia match')
        except Exception as err:print('Gaia request failed',repr(err)[:110],flush=True)
        for name in np.unique(x['name']):
            q=x[x['name']==name][0]
            print('nearest MPC distant',name,cat.near(q['mjd'],q['code'],q['ra'],q['dec'],1),flush=True)
        hits=intersections(g.state,g.epoch)
        extra=hits[~hits.mjd.isin(x['mjd'])]
        print('additional measurements',len(extra),extra.nsmallest(5,'sep').to_string(index=False),flush=True)
if __name__=='__main__':run()
