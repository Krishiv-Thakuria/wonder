"""Check independent camera coverage for the two distinct four-season fits."""
from dad_audit import data
from dad_result import solve
from dad_wide import folder
from survey_repeat import fetch
from survey_fields import exposures
from sky import AS,norm,vec,basis
from survey_api import ROOT
import pandas as pd,numpy as np
from orbit import Fit
from dad_validate import cols
import time,argparse


def predictions():
    a,m=data(False)
    e=exposures()
    e['mid']=e.mjd+e.exptime/172800.
    for _,r in a[~a.assigned].drop_duplicates('extra').iterrows():
        d=m.set_index('id').loc[(r.ids+' '+r.extra).split()].reset_index().sort_values('mjd')
        f=Fit(d.mjd.values,d.code.values.astype('S3'),d.ra.values,d.dec.values,
              np.where(d.code=='W84',.18,.30),epoch=r.epoch,limits=(51000.,62000.)).solve(r[cols].values.astype(float))
        c=d[d.code=='W84'].iloc[0]
        q=e[AS*norm(vec(c.ra,c.dec)-vec(e.ra,e.dec))<18*3600].copy()
        q=q[np.min(abs(q.mid.values[:,None]-d.mjd.values),axis=1)>2.]
        xy,cov,_=f.predict(q.mid.values,'W84')
        q['dist']=AS*norm(vec(*xy.T)-vec(q.ra,q.dec))/3600
        q['ra'],q['dec']=xy.T
        q['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
        q['day']=q.mid.astype(int)
        q=q[q.dist<.94].copy().sort_values('depth95',ascending=False)
        print(r.dad,len(q),'distinct dates',q.day.nunique(),flush=True)
        print(q.drop_duplicates('day')[['day','expnum','ra','dec','dist','sigma','filter','depth95']].head(8).round(4).to_string(index=False),flush=True)
        yield r.dad,f,q


def run(n):
    folder.mkdir(exist_ok=True,parents=True)
    for name,f,q in predictions():
        q.to_csv(folder/(name+'-pred.csv'),index=False)
        best=q[(q.depth95>22.8)&(q.sigma<5)].drop_duplicates('day').head(n)
        for v in best.itertuples():
            if (ROOT/'halt').exists() or (folder/'stop').exists():return
            h=q[q.day==v.day]
            u=vec(h.ra,h.dec)
            rad=np.max(AS*norm(u-vec(v.ra,v.dec)))+max(12,5*h.sigma.max())
            if rad>180:continue
            try:
                x=fetch(v.ra,v.dec,rad/3600,h.mjd.min()-.0001,h.mjd.max()+.0001)
            except Exception as err:
                print('error',str(err)[:100],flush=True)
                if getattr(getattr(err,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(40)
                continue
            z=x.merge(h[['exposure','mid','ra','dec','depth95','sigma']],on='exposure',suffixes=('','0'))
            z['sep']=AS*norm(vec(z.ra,z.dec)-vec(z.ra0,z.dec0))
            z=z.sort_values('sep')
            z.to_csv(folder/(name+'-'+str(v.day)+'.csv'),index=False)
            print(name,v.day,len(z),'rows exposures',z.exposure.nunique(),'within 1',sum(z.sep<1),
                  'within 3 sigma',sum(z.sep<3*z.sigma),flush=True)
            print(z[['measid','sep','sigma','mag_auto','filter','flags']].head(3).round(3).to_string(index=False),flush=True)
            time.sleep(25)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=0)
    run(p.parse_args().limit)
