"""Expand selected associations to reported parent groups. Hold out whole seasons."""
import numpy as np,pandas as pd
from sky import AS,DATA,rows,vec,norm,dot,unit,lonlat,tdb,observer,elements
from fourth import load_seeds
from tracks import load,group_rows
from refit import makefit
from known import Catalog
from anchors import vmag

def audit():
    data=rows()
    a,s=load_seeds('expanded')
    extra=pd.read_csv(DATA/'expanded/extra.csv')
    df=pd.read_csv(DATA/'expanded/fit.csv')
    frames,ids=load()
    cat=Catalog()
    for seed in df[df.joint<.3].seed:
        x=a.loc[seed]
        idx=x[['i','j','k']].astype(int).to_numpy()
        st=x[['x','y','z','vx','vy','vz']].to_numpy(dtype=float)
        raw=group_rows(frames,ids,s.orig.values[idx])
        other=data[extra[extra.seed==seed].row.values]
        seedobs=np.concatenate([raw,other])
        f=makefit(seedobs,x.epoch,st)
        full=[]
        for name in np.unique(seedobs['name']):
            expected=seedobs[seedobs['name']==name]
            subset=data[data['name']==name]
            for c in np.unique(expected['code']):
                t=expected['mjd'][expected['code']==c]
                full.append(subset[(subset['code']==c)&(abs(subset['mjd'][:,None]-t).min(axis=1)<90)])
        obs=np.unique(np.concatenate(full))
        obs=obs[np.argsort(obs['mjd'])]
        p,c,r=f.predict(obs['mjd'],obs['code'])
        ds=norm(vec(*p.T)-vec(obs['ra'],obs['dec']))*AS
        print('seed',seed,'names',sorted(set(obs['name'].astype(str))),'parent rows',len(obs),'max offset',round(float(ds.max()),3),flush=True)
        if ds.max()>2: continue
        allfit=makefit(obs,x.epoch,f.state)
        print('fit',round(float(allfit.rms),4),{k:round(float(v),4) for k,v in elements(allfit.state).items()})
        seasons=np.cumsum(np.r_[0,np.diff(obs['mjd'])>140])
        for season in np.unique(seasons):
            train=obs[seasons!=season]
            test=obs[seasons==season]
            g=makefit(train,x.epoch,allfit.state)
            p,c,r=g.predict(test['mjd'],test['code'])
            ds=norm(vec(*p.T)-vec(test['ra'],test['dec']))*AS
            a0=test[0]
            known=cat.near(a0['mjd'],a0['code'],a0['ra'],a0['dec'],1)
            _,_,delta=allfit.predict(test['mjd'],test['code'])
            rr=norm(allfit.g.integrate(allfit.state,x.epoch,test['mjd'].min()-3,test['mjd'].max()+2)(tdb(test['mjd']))[:,:3])
            H=vmag(test)-5*np.log10(np.median(rr*delta))
            print(season,len(test),'r,V proxy H',round(float(rr.mean()),2),round(float(H),2),'holdout RMS',round(float(np.sqrt(np.mean(ds**2))),3),'max sigma',round(float(np.sqrt(np.linalg.eigvalsh(c)).max()),3),known,flush=True)
if __name__=='__main__':audit()

def fk127():
    """Independent comparison of the final pair with a JPL Horizons ephemeris."""
    import requests,io
    from recover import itf
    obs=itf('y038904')
    dest=DATA/'434194.txt'
    if not dest.exists():
        params=dict(format='json',COMMAND="'434194;'",CENTER="'T09'",
                    TLIST="'"+'\n'.join(str(x+2400000.5) for x in obs['mjd'])+"'",
                    QUANTITIES="'1,9'",ANG_FORMAT="'DEG'",CSV_FORMAT="'YES'",EXTRA_PREC='YES')
        r=requests.get('https://ssd.jpl.nasa.gov/api/horizons.api',params=params,timeout=120)
        r.raise_for_status()
        dest.write_text(r.json()['result'])
    records=dest.read_text().split('$$SOE')[1].split('$$EOE')[0]
    coords=np.loadtxt(io.StringIO(records),usecols=(3,4),delimiter=',')
    print('Horizons 2003 FK127, arcsec',norm(vec(obs['ra'],obs['dec'])-vec(*coords.T))*AS)

if __name__=='__main__': fk127()
