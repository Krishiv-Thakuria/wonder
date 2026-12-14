"""Seek other nights for the tightest z fit, including multi-detection objects."""
import argparse,time,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from sky import norm,vec,AS
from orbit import Fit
from crowded_confirmation import out,cols,filters
from survey_api import nsc,write
from survey_fields import exposures
from dense_validation import holdout

saved=Path('measurements')
name='red-180'
center=(37.,-4.5)


def best():
    a=pd.read_csv(saved/'z-refit.csv')
    r=a[a.hold<1].sort_values('rms').iloc[0]
    d=pd.read_csv(saved/'z-six.csv').set_index('id').loc[r.ids.split()].sort_values('mjd')
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.20,epoch=r.epoch,limits=(55000,60900)).solve(r[cols].values.astype(float))
    print('fit',round(f.rms,5),'span',round(np.ptp(d.mjd),2),'flagged',sum(d['flags']!=0),flush=True)
    return d,f


def dates(d,f):
    e=exposures().sort_values('mjd').reset_index(drop=True)
    e=e[(e.mjd>55000)&(e.mjd<60899)&(norm(vec(e.ra,e.dec)-vec(*center))*AS<2.3*3600)].copy()
    e['mid']=e.mjd+e.exptime/172800.
    e=e[np.min(abs(e.mid.values[:,None]-d.mjd.values),axis=1)>.55].copy()
    rd,cov,_=f.predict(e.mid.values,'W84')
    e['ra0'],e['dec0']=rd.T
    e['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    e['dist']=AS*norm(vec(e.ra,e.dec)-vec(*rd.T))/3600.
    e['day']=e.mid.astype(int)
    e['margin']=e.depth95+e['filter'].map(filters)-d.V.median()
    a=e[(e.dist<1.)&(e.sigma<1.5)].copy()
    print('predictions',len(a),'dates',a.day.nunique(),'max dt',round(max(abs(a.mid-f.epoch)),2),flush=True)
    return a


def fetch(a):
    groups=[]
    for k,g in a.groupby('day'):
        x,y=g.ra0.mean(),g.dec0.mean()
        r=max(AS*norm(vec(x,y)-vec(g.ra0,g.dec0)))+8.
        groups.append(f'q3c_radial_query(ra,dec,{x:.8f},{y:.8f},{r/3600:.8f})')
    data=[]
    for i in range(0,len(groups),16):
        sql='select id,ra,dec,mjd,ndet,deltamjd,flags,least(gmag,rmag,imag,zmag,vrmag) as mag from nsc_dr2.object where deltamjd<0.5 and ('+' or '.join(groups[i:i+16])+')'
        key=hashlib.sha256(sql.encode()).hexdigest()[:16]
        p=out/(name+'-'+key+'.csv.gz')
        if not p.exists():
            t=nsc(sql,timeout=90)
            if not t.startswith(b'id,ra,dec,mjd,') or not t.endswith(b'\n'):raise ValueError('bad response')
            write(p,t)
            time.sleep(4)
        x=pd.read_csv(p)
        print('batch',i,'rows',len(x),flush=True)
        data.append(x)
    return pd.concat(data,ignore_index=True).drop_duplicates('id')


def analyze(d,f,a,q):
    near=np.min(abs(q.mjd.values[:,None]-a.mid.values),axis=1)<.28
    x=q[near&(np.min(abs(q.mjd.values[:,None]-d.mjd.values),axis=1)>.55)].copy()
    print('returned',len(q),'compatible dates',len(x))
    if len(x):
        # A singleton is timestamped at the start of a visit. For
        # merged sources without a start-time match keep the catalog
        # epoch. A close match then requires its individual exposures.
        dt=abs(x.mjd.values[:,None]-a.mjd.values)
        ix=dt.argmin(axis=1)
        good=(dt.min(axis=1)<.000005)&(x.ndet.values==1)
        x['mid']=np.where(good,a.mid.values[ix],x.mjd.values)
        pos=f.predict(x.mid.values,'W84')[0]
        x['sep']=AS*norm(vec(*pos.T)-vec(x.ra,x.dec))
        print('within 1.5 arcsec',sum(x.sep<1.5),'within 3',sum(x.sep<3))
        print(x.sort_values('sep').head(6).round(5).to_string(index=False))
        six=pd.read_csv(saved/'z-six.csv').set_index('id')
        for r in x[x.sep<1.5].itertuples():
            if r.id not in six.index:continue
            m=pd.concat([d,six.loc[[r.id]]]).sort_values('mjd')
            z=holdout(m,f.epoch,f.state)
            print('previously tested',r.id,'combined',len(m),'flagged',sum(m['flags']!=0),
                  'RMS',round(z['rms'],5),'worst omission',round(z.get('hold',np.nan),5))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--fetch',action='store_true')
    p.add_argument('--plan',action='store_true')
    args=p.parse_args()
    d,f=best()
    if args.fetch or args.plan:
        a=dates(d,f)
        if args.plan:raise SystemExit
        q=fetch(a)
        out.mkdir(exist_ok=True,parents=True)
        a[['expnum','mjd','mid','ra0','dec0','day','sigma','dist','margin']].to_csv(out/(name+'-dates.csv'),index=False)
        q.to_csv(out/(name+'-objects.csv'),index=False)
    else:
        a=pd.read_csv(saved/(name+'-dates.csv'))
        q=pd.read_csv(saved/(name+'-objects.csv'))
        pos=f.predict(a.mid.values,'W84')[0]
        assert max(AS*norm(vec(*pos.T)-vec(a.ra0,a.dec0)))<.005
        print('predictions',len(a),'dates',a.day.nunique())
    analyze(d,f,a,q)
