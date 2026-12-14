"""Independent fits, size estimate and a search at the predicted positions."""
from b1_orbit import solve,log,predict,uncertainty,positions,withhold,groups,folder
from survey_fields import exposures
from sky import AS,vec,norm,rows,elements,observer,tdb,unit
import numpy as np,pandas as pd
from astropy.time import Time
import argparse

earlier=['HvxF1et','Hy1e2Ao']


def allpositions():
    d,b=positions()
    w=rows()
    q=w[(w['code']==b'W84')&np.isin(np.char.strip(w['name']),[z.encode() for z in earlier])]
    a=pd.DataFrame({n:q[n] for n in ['mjd','ra','dec','mag','line']})
    a['id']=np.char.strip(np.char.decode(q['name']))
    a['filter']=np.char.strip(np.char.decode(q['band']))
    a['station']='W84'
    a['year']=2019
    x=pd.concat([d,a],ignore_index=True).sort_values('mjd').reset_index(drop=True)
    assert len(x)==26
    return x,b


def test(f,d):
    xy,c,_=f.predict(d.mjd.values,d.station.values)
    error=AS*norm(vec(*xy.T)-vec(d.ra,d.dec))
    return error,np.sqrt(np.linalg.eigvalsh(c)[:,1])


def assess(d,f):
    d=d.copy()
    d['residual']=norm(f.res)
    checks={'2019 ITF':d.id.isin(earlier),'2019 NSC':d.line==0,
            '2020':d.year==2020,'2021':d.year==2021}
    for status,omit in checks.items():
        g=solve(d[~omit],f)
        delta,axes=test(g,d[omit])
        d.loc[omit,'omitted']=delta
        d.loc[omit,'major']=axes
        print(status,'omitted',sum(omit),'train a',round(elements(g.state)['a'],4),
              'predict rms',round(np.mean(delta**2)**.5,4),'max',round(max(delta),4),
              'median sigma',round(np.median(axes),3),flush=True)
    # Each instrument night may have an unknown common offset.
    scale=.2*np.sqrt(d.groupby(d.mjd.astype(int)).mjd.transform('size').to_numpy())
    alt=solve(d,f,scale)
    print('capped rms',alt.rms,'semimajor',elements(alt.state)['a'],flush=True)
    d['cappedResidual']=test(alt,d)[0]
    return d,alt


def size(d,f):
    # VR transformed by +0.10 mag as in the blind search. Keep ITF V as given.
    delta=np.where(d['filter'].eq('VR'),.10,0.)
    t=tdb(d.mjd.values)
    o=observer(d.mjd.values,d.station.values)
    u,_,rho=f.evaluate(f.state,t,o)
    r=norm(o+u*rho[:,None])
    h=d.mag.values+delta-5*np.log10(r*rho)
    d=d.copy()
    d['H']=h
    print(d.groupby(['id','filter']).H.agg(['count','median']).round(3).to_string(),flush=True)
    good=d['filter'].isin(['V','VR'])&d.mag.notna()
    a=d[good].groupby(d.mjd.astype(int)).H.median()
    H=a.median()
    print('nominal H',H,'night medians',a.values.round(2),'diameter at p=.04 .12 .25',
          np.round(1329*10**(-H/5)/np.sqrt([.04,.12,.25]),2),
          'p400',(1329*10**(-H/5)/400)**2,flush=True)
    return d


def earlier_visits(f):
    a=exposures()
    z=a[(a.ra.between(343,357))&(a.dec.between(-13.,-3.))&(a.mjd<58600)].copy()
    z['mid']=z.mjd+z.exptime/172800.
    rd,cov,rho=f.predict(z.mid.values,'W84')
    z['pred_ra'],z['pred_dec']=rd.T
    z['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    z['sep']=AS*norm(vec(*rd.T)-vec(z.ra,z.dec))/3600
    z['Vlim']=z.depth95+z['filter'].map({'VR':.1,'z':.68,'r':.30,'i':.54,'g':-.43})
    z=z[z.sep<1.12].sort_values('Vlim',ascending=False)
    z.to_csv(folder/'earlyvisits.csv',index=False)
    print('earlier visits',len(z))
    print(z[['expnum','mid','filter','Vlim','sep','pred_ra','pred_dec','sigma']].head(10).round(4).to_string(index=False))


def run(d,b):
    f=solve(d,b)
    log(f)
    x,alt=assess(d,f)
    x=size(x,f)
    x.to_csv(folder/'all.csv',index=False,float_format='%.9f')
    np.savez(folder/'full.npz',state=f.state,epoch=f.epoch,cov=f.cov)
    days=[f'{year}-09-15' for year in range(2013,2029)]
    pred=predict(f,days)
    pred['capped']=predict(alt,days).major
    pred.to_csv(folder/'forecast.csv',index=False,float_format='%.9f')
    print(pred.tail(6).round(5).to_string(index=False))
    uncertainty(f)
    earlier_visits(f)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    a=p.parse_args()
    if a.frozen:
        from types import SimpleNamespace
        import json
        folder.mkdir(parents=True,exist_ok=True)
        b=json.load(open('measurements/b1_state.json'))
        d=pd.read_csv('measurements/b1.csv',keep_default_na=False,na_values=[''])
        d=d[['id','mjd','ra','dec','mag','filter','station','line','year']]
        b=SimpleNamespace(epoch=b['epoch'],state=np.array(b['state']))
        f=solve(d,b)
        log(f)
        x,alt=assess(d,f)
        size(x,f)
        uncertainty(f)
    else:run(*allpositions())
