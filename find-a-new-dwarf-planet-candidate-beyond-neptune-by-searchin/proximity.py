"""Refine near neighbours from an osculating-element screen of the MPC ITF."""
from sky import DATA,AS,C,tdb,norm,unit,vec,observer,MU,rows
from orbit import Fit
from known import Catalog
from recover import itf
import numpy as np,pandas as pd,json

def state(cat,j):
    m,e,a=cat.M[j],cat.e[j],cat.a[j]
    E=m
    for k in range(20):
        E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    r=cat.p[j]*(np.cos(E)-e)+cat.q[j]*np.sqrt(1-e*e)*np.sin(E)
    v=-cat.p[j]*np.sin(E)+cat.q[j]*np.sqrt(1-e*e)*np.cos(E)
    return np.r_[cat.S[j]+r*a,cat.V[j]+v*np.sqrt(MU/a)/(1-e*np.cos(E))]

def compare(cat,a,j):
    f=Fit(a['mjd'],a['code'],a['ra'],a['dec'],.2,epoch=cat.t[j])
    p,_,_=f.evaluate(state(cat,j),f.t,f.obs)
    return norm(p-f.v)*AS

def screen():
    cat=Catalog()
    data=rows()
    allrows=[]
    for i,idx in enumerate(json.load(open(DATA/'anchor_ids.json'))):
        a=data[idx]
        q=a[0]
        u=cat.approx(float(tdb(q['mjd'])),observer(a['mjd'][:1],a['code'][:1])[0])
        d=norm(u-vec(q['ra'],q['dec']))*AS
        for j in np.flatnonzero(d<450):
            ds=compare(cat,a,j)
            allrows.append(dict(id=i,name=q['name'].decode().strip(),other=cat.name[j],
                                approx=d[j],min=ds.min(),max=ds.max(),median=np.median(ds)))
    results=pd.DataFrame(allrows)
    results.to_csv(DATA/'neighbors.csv',index=False)
    print('tested',len(results),'arcs',results.id.nunique(),'within 1 arcsec throughout',len(results[results['max']<1]))
    print(results.nsmallest(20,'max').round(4).to_string(index=False))

def horizons():
    import requests,io,time
    for track,mpcid in [('S70510D','470308'),('S70514A','278361')]:
        a=itf(track)
        a=a[a['code']==b'675']
        where=DATA/(mpcid+'.txt')
        if not where.exists():
            params=dict(format='json',COMMAND="'"+mpcid+";'",CENTER="'675'",
                        TLIST="'"+'\n'.join(str(x+2400000.5) for x in a['mjd'])+"'",
                        QUANTITIES="'1,9'",ANG_FORMAT="'DEG'",CSV_FORMAT="'YES'",EXTRA_PREC='YES')
            r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=params,timeout=120)
            r.raise_for_status()
            where.write_text(r.json()['result'])
            time.sleep(3)
        records=where.read_text().split('$$SOE')[1].split('$$EOE')[0]
        coords=np.loadtxt(io.StringIO(records),usecols=(3,4),delimiter=',')
        print('Horizons',track,mpcid,'separations in arcsec',norm(vec(a['ra'],a['dec'])-vec(*coords.T))*AS)

if __name__=='__main__':
    screen()
    horizons()

def published():
    """Compare station 675 entries with the dated public MPC archive."""
    import time,requests
    for mpcid in ['470308','278361']:
        cache=DATA/(mpcid+'.obs80')
        if not cache.exists():
            body={'desigs':[mpcid],'output_format':['OBS80']}
            url='https://data.minorplanetcenter.net/api/get-obs'
            r=requests.get(url,json=body,timeout=45)
            if r.status_code!=200:
                time.sleep(3)
                r=requests.post(url,json=body,timeout=45)
            r.raise_for_status()
            cache.write_text(r.json()[0]['OBS80'])
            time.sleep(3)
        print(mpcid)
        print('\n'.join(l for l in cache.read_text().splitlines() if '2007 05' in l and '675' in l[-5:]))
if __name__=='__main__':published()
