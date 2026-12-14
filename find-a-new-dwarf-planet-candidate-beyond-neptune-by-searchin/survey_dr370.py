"""Restore the three overlapping 2015 arcs and test the proposed 2017 track."""
import json,argparse
import numpy as np,pandas as pd
from survey_api import ROOT
from survey_extend import solve,archive,Catalog,state,predicted,rms
from sky import AS,vec,norm,dtype,rows,elements
from astropy.time import Time

def compare(frozen):
    if frozen:
        d=pd.read_csv('measurements/dr370.csv')
    else:
        d=restore()
    return analyze(d)


def restore():
    folder=ROOT/'long'
    trials=[json.loads((folder/f'wide-0063-{i}.json').read_text()) for i in (1,2,3)]
    ids=sorted(set(i for s in trials for i in s['ids']))
    src=pd.read_csv(ROOT/'wide'/'0063.sources.csv.bz2')
    d=src[src.id.isin(ids)].copy()
    return d[['mjd','id','expnum','filter','ra','dec','mag','err','flags']]


def analyze(d):
    print(d[['mjd','id','ra','dec','mag']].to_string(index=False))
    u=np.zeros(len(d),dtype=dtype)
    for k in ['ra','dec','mag','mjd']:u[k]=d[k]
    u['code']=b'W84'
    raw=rows()
    w=raw[np.char.strip(raw['name'])==b'H281714']
    print(w,flush=True)
    print(Time(w['mjd'],format='mjd').isot,flush=True)
    prior=archive('2015 DR370')
    print(len(prior),'public positions',Time([min(prior['mjd']),max(prior['mjd'])],format='mjd').isot)
    cat=Catalog()
    j=np.flatnonzero(cat.name=='2015 DR370').item()
    fit=solve(prior,state(cat,j),cat.t[j])
    print('known',fit.rms,elements(fit.state))
    for tag,group in [('archive search',u),('anonymous track',w)]:
        errors,sig=predicted(fit,group)
        nearest=[]
        for obs in group:
            diff=abs(prior['mjd']-obs['mjd'])*86400
            z=prior[diff<3.]
            ds=AS*norm(vec(z['ra'],z['dec'])-vec(obs['ra'],obs['dec']))
            nearest.append((float(np.min(diff)),float(min(ds,default=np.inf))))
        print(tag,'offsets',errors,'sigma',sig,'overlap',np.round(nearest,4),flush=True)
    before,sig=predicted(fit,u)
    full=np.r_[prior,u]
    augmented=solve(full,fit.state,fit.epoch)
    print('full',augmented.rms,'new',rms(norm(augmented.res[-len(u):])))
    out=d.copy()
    out['before'],out['sigma']=before,sig
    out['nearest_seconds']=np.min(abs(u['mjd'][:,None]-prior['mjd']),axis=1)*86400
    out['joint']=norm(augmented.res[-len(u):])
    for day in np.unique(u['mjd'].astype(int)):
        m=full['mjd'].astype(int)==day
        g=solve(full[~m],fit.state,fit.epoch)
        ix=u['mjd'].astype(int)==day
        out.loc[ix,'held']=predicted(g,u[ix])[0]
    print(out[['id','before','sigma','joint','held']].round(4).to_string(index=False))
    print('new rms original, held',rms(before),rms(out.held))
    from orbit import Fit
    def cap(k):
        a=full[:k]
        _,ix,n=np.unique(a['mjd'].astype(int),return_inverse=True,return_counts=True)
        err=np.where(a['code']==b'X05',.15,.20)*np.sqrt(n[ix])
        return Fit(a['mjd'],a['code'],a['ra'],a['dec'],err[:k],
                   epoch=fit.epoch,limits=(52000.,62200.)).solve(fit.state)
    for f in [fit,augmented,cap(len(prior)),cap(len(full))]:
        t=Time(['2027-03-01','2028-03-01']).mjd
        _,cov,_=f.predict(t,'500')
        print('formal major axes',np.sqrt(np.linalg.eigvalsh(cov)[:,1]))
    ROOT.mkdir(exist_ok=True,parents=True)
    out.to_csv(ROOT/'dr370.csv',index=False,float_format='%.10f')
    joint=solve(np.r_[prior,w],fit.state,fit.epoch)
    print('including anonymous',joint.rms,norm(joint.res[-len(w):]),elements(joint.state))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    compare(p.parse_args().frozen)
