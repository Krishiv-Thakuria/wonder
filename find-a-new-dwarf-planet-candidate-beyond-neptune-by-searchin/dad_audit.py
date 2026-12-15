"""Use DOP853 to test the four-season links, including full-visit residuals."""
from dad_wide import folder
from dad_result import out,solve
from dad_validate import cols,AS,norm,vec,elements
from season_identify import lookup
from survey_api import ROOT
from pathlib import Path
import pandas as pd,numpy as np
import time,argparse,requests


def data(freeze):
    if freeze:
        for src,dest in [('joint','orbits'),('joint-obs','obs')]:
            d=pd.read_csv(folder/(src+'.csv.gz'),dtype={'name':str,'code':str})
            d.to_csv(out/('dad-four-'+dest+'.csv'),index=False)
    return [pd.read_csv(out/('dad-four-'+name+'.csv'),dtype={'name':str,'code':str}) for name in ('orbits','obs')]


def foreground(queries):
    path=folder/'foreground'
    path.mkdir(exist_ok=True)
    for v in queries:
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        cached=(path/(v.id+'.txt')).exists()
        try:
            t=lookup(v,path,v.code)
            print('query',v.id,v.code,v['name'],flush=True)
            for line in t.splitlines():
                if '|' in line and not line.startswith('#'):print(' ',line[:172],flush=True)
        except (requests.RequestException,ValueError) as e:
            print('failed',v.id,str(e)[:60],flush=True)
            if getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):break
        if not cached:time.sleep(20)


def audit(freeze=False,live=False):
    a,m=data(freeze)
    print(len(a),'solutions',sum(~a.assigned),'unassigned',flush=True)
    queries=[]
    seen=set()
    report=[]
    for _,r in a.iterrows():
        d=m.set_index('id').loc[(r.ids+' '+r.extra).split()].reset_index().sort_values('mjd')
        d['group']=(d.mjd.diff().fillna(0)>1.).cumsum()
        assert d.group.nunique()==4
        f=solve(d,r)
        assert abs(f.rms-r.rms)<.001
        if r.assigned:continue
        tag=tuple(d.mjd)
        if tag in seen:continue
        seen.add(tag)
        print('case',r.fit,r.dad,'rms',round(f.rms,5),'chi2',round(f.chi2,3),'dof',2*len(d)-6,'elements',
              {k:round(float(v),3) for k,v in elements(f.state).items()},flush=True)
        for key,u in d.groupby('group'):
            g=solve(d,r,key)
            pred,cov,_=g.predict(u.mjd.values,u.code.values.astype('S3'))
            err=AS*norm(vec(*pred.T)-vec(u.ra,u.dec))
            sig=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
            pos=f.predict(u.mjd.values,u.code.values.astype('S3'))[0]
            span=24*np.ptp(u.mjd)
            def motion(x):return (x[-1]-x[0])*AS
            true=motion(vec(u.ra,u.dec))
            expected=motion(vec(*pos.T))
            v=u.iloc[0]
            queries.append(v)
            report.append(dict(dad=r.dad,first=v.id,code=v.code,name=v['name'],minutes=60*span,
                          observed=norm(true),predicted=norm(expected),delta=norm(true-expected),
                          held=err.max(),sigma=sig.max(),a=elements(g.state)['a']))
    x=pd.DataFrame(report)
    print(x.round(4).to_string(index=False),flush=True)
    if live:foreground(queries)
    return x


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--live',action='store_true')
    a=p.parse_args()
    audit(a.freeze,a.live)
