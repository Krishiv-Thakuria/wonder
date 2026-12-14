"""Audit 2017–2021 B1 measurements, including held seasons and shared errors."""
from b1_archive import model,folder
from b1_orbit import solve,predict
from b1_full import test
import pandas as pd,numpy as np
from sky import norm,elements
import argparse


def fresh():
    d=pd.read_csv('measurements/b1.csv')
    d['source']=np.where(d.line==0,'NSC','ITF')
    members=pd.read_csv(folder/'merged.csv')
    x=members[members.new].copy().rename(columns={'measid':'id','mag_auto':'mag'})
    x['mjd']=x.mid
    x['station']='W84'
    x['source']='group'
    x['year']=2019
    p=pd.read_csv(folder/'pair.csv')
    p['id']=p.exp.astype(str)
    p['station']='W84'
    p['source']='pixel'
    p['filter']=p.band
    p['year']=2017
    y=pd.concat([p,d,x],ignore_index=True).sort_values('mjd').reset_index(drop=True)
    y=y[['id','source','station','mjd','year','ra','dec','filter','mag']]
    assert len(y)==54 and np.diff(y.mjd.values).min()>2/86400
    return y


def analysis(x):
    base=model()
    x=x.copy()
    x['initial']=test(base,x)[0]
    y=x[x.source=='group']
    print('additional NSC',len(y),'RMS',np.mean(y.initial**2)**.5,'max',max(y.initial))
    print('held 2017 centroid errors',x[x.year==2017].initial.values)
    print('span days',np.ptp(x.mjd),'nights',x.mjd.astype(int).nunique())
    f=solve(x,base)
    x['residual']=norm(f.res)
    for capped in (False,True):
        x['sigma']=.20
        if capped:x['sigma']=.20*np.sqrt(x.groupby(x.mjd.astype(int)).mjd.transform('size'))
        g=solve(x,f,x.sigma.values)
        u=elements(g.state)
        print('capped',capped,'rms',g.rms,'max',max(norm(g.res)),
              {key:round(float(u[key]),6) for key in ['r','a','e','q','inc']})
        for y,z in x.groupby('year'):
            v=x[x.year!=y]
            t=solve(v,g,v.sigma.values)
            err,major=test(t,z)
            x.loc[z.index,'heldCap' if capped else 'held']=err
            x.loc[z.index,'formalCap' if capped else 'formal']=major
            print('omit',y,'n',len(z),'rms',round(np.mean(err**2)**.5,4),'max',round(max(err),4),
                  'major',round(np.median(major),4))
    w=x[~x.source.eq('group')&~x.id.eq('669466')]
    alt=solve(w,f)
    print('27-point primary rms',alt.rms)
    days=[f'{y}-09-15' for y in range(2014,2029)]
    p=predict(f,days)
    altp=predict(g,days)
    p['cap_major']=altp.major
    p['cap_ra']=altp.ra
    p['cap_dec']=altp.dec
    print(p.tail(4).round(6).to_string(index=False))
    np.savez(folder/'expanded.npz',state=f.state,epoch=f.epoch,cov=f.cov)
    x.drop(columns=['sigma']).to_csv(folder/'expanded.csv',index=False,float_format='%.9f')
    p.to_csv(folder/'expanded-forecast.csv',index=False,float_format='%.9f')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    folder.mkdir(exist_ok=True,parents=True)
    x=pd.read_csv('measurements/b1_extended.csv') if p.parse_args().frozen else fresh()
    analysis(x)
