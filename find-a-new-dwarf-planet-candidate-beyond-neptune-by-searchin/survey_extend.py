"""Find NSC detections beyond the published arcs of the control objects."""
from pathlib import Path
import time,argparse,subprocess
import numpy as np,pandas as pd
from astropy.time import Time
from survey_api import ROOT
from survey_control import alltruth
from sky import DATA,AS,vec,norm,dtype,stations,elements,basis
from known import Catalog
from proximity import state
from duplicate import archive
from fink_known import solve

dest=ROOT/'extensions'


def candidates():
    d=alltruth()
    d=d[d.match].drop_duplicates('id').copy()
    years={s[166:194].strip():s[127:136] for s in (DATA/'Distant.txt').read_text().splitlines() if len(s)>170}
    d['years']=d.name.map(years)
    d['year']=Time(d.mid.values,format='mjd').ymdhms.year
    w=d[d.years.str.match(r'\d{4}-\d{4}',na=False)]
    return w[(w.year<w.years.str[:4].astype(int))|(w.year>w.years.str[-4:].astype(int))].copy()


def measured(c):
    samples=[]
    for tile,g in c.groupby('tile'):
        raw=pd.read_csv(ROOT/'fields'/f'{int(tile):04d}.csv.gz')
        q=g[['id','name','tile','expnum','mid','filter','sepNSC','years']].merge(raw,on='id',validate='one_to_one')
        assert len(q)==len(g)
        samples.append(q)
    return pd.concat(samples).sort_values('mid').reset_index(drop=True)


def predicted(f,obs):
    rd,cov,_=f.predict(obs['mjd'],obs['code'])
    err=AS*norm(vec(*rd.T)-vec(obs['ra'],obs['dec']))
    return err,np.sqrt(np.linalg.eigvalsh(cov)[:,1])


def rms(x):return float(np.mean(np.asarray(x)**2)**.5)


def solution(cat,name,d):
    old=archive(name)
    if len(old)<5:raise ValueError('few prior observations')
    # Do not count a revised catalog arc or an already reported measurement.
    add=(d.mid<old['mjd'].min()-90)|(d.mid>old['mjd'].max()+90)
    d=d[add].copy().reset_index(drop=True)
    if not len(d):raise ValueError('archive no longer extends by 90 days')
    if not set(old['code'])<=set(stations()):raise ValueError('unknown station')
    j=np.flatnonzero(cat.name==name).item()
    st=state(cat,j)
    t=cat.t[j]
    b=np.zeros(len(d),dtype=dtype)
    b['mjd']=d.mid
    b['code']=b'W84'
    b['band']=d['filter'].values.astype('S1')
    for col in ('mag','ra','dec'):b[col]=d[col]
    prior=solve(old,st,t)
    d['before'],d['uncertainty']=predicted(prior,b)
    full=np.r_[old,b]
    f=solve(full,prior.state,t)
    d['residual']=norm(f.res[-len(b):])
    night=np.cumsum(np.diff(b['mjd'],prepend=b['mjd'][0])>.4)
    d['held']=np.nan
    for day in np.unique(night):
        take=day==night
        tmp=prior if take.all() else solve(np.r_[old,b[~take]],f.state,t)
        d.loc[take,'held']=predicted(tmp,b[take])[0]
    # Include a correlated-error sensitivity check. No night then receives
    # more combined weight than one independent NSC position.
    weights=np.sqrt(np.bincount(night)[night])
    from orbit import Fit
    alt=Fit(full['mjd'],full['code'],full['ra'],full['dec'],
            np.r_[np.where(old['code']==b'X05',.15,.20),weights*.20],
            epoch=t,limits=(min(52000.,full['mjd'].min()-10),62200.)).solve(f.state)
    when=Time(['2027-06-01','2028-06-01']).mjd
    def forecast(q):
        xy,c,_=q.predict(when,'500')
        return xy,np.sqrt(np.linalg.eigvalsh(c)[:,1])
    _,orig=forecast(prior)
    xy,updated=forecast(f)
    _,capped=forecast(alt)
    el=elements(f.state)
    rec=dict(name=name,old=len(old),new=len(d),nights=len(np.unique(night)),
             prior_yr=np.ptp(old['mjd'])/365.25,joint_yr=np.ptp(full['mjd'])/365.25,
             oldRMS=prior.rms,predRMS=rms(d.before),predMax=d.before.max(),
             heldMax=d.held.max(),jointRMS=f.rms,newRMS=rms(d.residual),a=el['a'],q=el['q'],
             before2028=orig[1],after2028=updated[1],capped2028=capped[1])
    tag=name.replace(' ','_')
    d.to_csv(dest/(tag+'-positions.csv'),index=False)
    np.savez(dest/(tag+'-solution.npz'),state=f.state,cov=f.cov,epoch=t)
    pd.DataFrame(dict(mjd=when,ra=xy[:,0],dec=xy[:,1],before=orig,after=updated,capped=capped)).to_csv(
        dest/(tag+'-forecast.csv'),index=False)
    return rec


def run(minutes,which):
    end=time.time()+60*minutes
    dest.mkdir(exist_ok=True)
    if not (DATA/'parse').exists():
        subprocess.run(['c++','-std=c++17','-O3','parse.cpp','-o',str(DATA/'parse')],check=True)
    cat=Catalog()
    visited=set()
    results={}
    while True:
        q=candidates()
        for name in q.name.value_counts().index:
            if which and name!=which:continue
            group=q[q.name==name]
            key=(name,tuple(sorted(group.id)))
            if key in visited:continue
            visited.add(key)
            try:
                rec=solution(cat,name,measured(group))
                results[name]=rec
                print(name,rec['old'],rec['new'],'positions',rec['nights'],'nights',
                    'prediction RMS',round(rec['predRMS'],3),'joint RMS',round(rec['jointRMS'],3),
                    'years',round(rec['prior_yr'],2),round(rec['joint_yr'],2),flush=True)
                pd.DataFrame(results.values()).to_csv(dest/('summary.csv' if not which else 'one.csv'),index=False)
            except Exception as e:print('skipped',name,repr(e)[:165],flush=True)
        if time.time()>end or (ROOT/'halt').exists():break
        time.sleep(120)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    p.add_argument('--name')
    args=p.parse_args()
    run(args.minutes,args.name)
