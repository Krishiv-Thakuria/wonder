"""Discover nearby Legacy Surveys single exposures, then test exact sky paths.
The spatial and date cuts define a targeted sample, not all-sky completeness.
"""
from pathlib import Path
import requests,re,time
import numpy as np,pandas as pd
from sky import DATA,vec,norm,AS,observer,tdb,planet,unit,dot
from revisit import two,three
from ps1 import model
from legacy import request,frames,score
from astropy.time import Time

def listing(ra,dec):
    d=DATA/'listings'
    d.mkdir(exist_ok=True)
    p=d/('%.5f-%.5f.html'%(ra,dec))
    if not p.exists():
        try:
            r=requests.get('https://www.legacysurvey.org/viewer/exposures/',params={'ra':ra,'dec':dec,'layer':'ls-dr10'},timeout=90)
            r.raise_for_status()
            p.write_bytes(r.content)
        finally: time.sleep(5)
    pattern=r'>decam ([^ ]+) (\d+) ([NS]\d+)</a>, ([\d.]+) sec .*?= MJD ([\d.]+)'
    for b,e,c,t,m in re.findall(pattern,p.read_text()):
        yield dict(ra=ra,dec=dec,band=b,exp=int(e),chip=c,exptime=float(t),mjd=float(m)+float(t)/172800.)

def setup(label):
    if label.startswith('near_brief_'):
        from survivors import candidate
        f,raw,_=candidate('near_brief',int(label.split('_')[-1]))
        return f,raw['mjd']
    if label=='d54':return three()
    if label=='gct':return two()
    s=pd.read_csv(DATA/'W84.csv')
    return model(),s.mjd.values

def select(label):
    dest=DATA/('sweep-'+label+'.csv')
    f,used=setup(label)
    grid=np.arange(56190.,59750.,18.)
    pos,_,_=f.predict(grid,'W84')
    u=vec(*pos.T)
    tosun=unit(planet(tdb(grid),10)-observer(grid,'W84'))
    good=np.flatnonzero(dot(u,tosun)<-.15)
    chosen=[]
    for i in good:
        if not chosen or norm(u[chosen]-u[i]).min()*AS>1800:chosen.append(i)
    print(label,'fields',len(chosen),flush=True)
    allrows=[]
    for n,i in enumerate(chosen):
        try: allrows.extend(list(listing(*pos[i])))
        except requests.RequestException as err: print(label,'field',n,'unavailable',str(err)[:70],flush=True)
        if n%10==0:print(label,'field',n,'records',len(allrows),flush=True)
    if not allrows:return
    df=pd.DataFrame(allrows)
    pred,cov,_=f.predict(df.mjd.values,'W84')
    df['pred_ra'],df['pred_dec']=pred.T
    df['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    df['distance']=norm(vec(*pred.T)-vec(df.ra.values,df.dec.values))*AS/3600
    df['gap']=abs(df.mjd.values[:,None]-used).min(axis=1)
    df=df.sort_values('distance').drop_duplicates('exp')
    df=df[(df.distance<.82)&(df.gap>.5)&(df.exptime>=40)&(df.sigma<12)]
    df.to_csv(dest,index=False)
    print(label,'selected',len(df),'nights',len(np.unique(df.mjd.astype(int))),flush=True)

def test(label,maximum=30):
    f,used=setup(label)
    path=DATA/('sweep-'+label+'.csv')
    if not path.exists():return
    d=pd.read_csv(path)
    # Prefer longer exposures and smaller prediction error. Retain at most
    # one cutout per night. Score every exposure inside the retrieved stamp.
    d['rank']=d.exptime/(1+d.sigma)*(1-.4*d.distance)
    d=d.sort_values('rank',ascending=False)
    results=[]
    seen=set()
    calls=0
    for r in d.itertuples():
        if int(r.mjd) in seen:continue
        seen.add(int(r.mjd))
        key=label+'_'+str(r.exp)
        calls+=1
        if calls>maximum:break
        try:
            p=request(key,r.pred_ra,r.pred_dec,size=128)
            raw=list(frames(p))
            if not raw:continue
            ts=np.array([x['mjd_obs']+x['exptime']/172800. for x,_,_,_ in raw])
            co,cov,_=f.predict(ts,'W84')
            sep=norm(vec(*co.T)-vec(r.pred_ra,r.pred_dec))*AS
            for j in np.flatnonzero((sep<14)&(np.abs(ts-r.mjd)<.45)):
                out=score(raw[j],co[j])
                if not out:continue
                rec=dict(tag=key,ra=co[j,0],dec=co[j,1],gap=r.gap,sigma=np.sqrt(np.linalg.eigvalsh(cov[j]).max()),**out)
                results.append(rec)
                print(label,key,out['exp'],out['band'],round(out['mjd'],5),round(out['sn'],3),round(out['mag'],2),flush=True)
            if results:pd.DataFrame(results).to_csv(DATA/('hits-'+label+'.csv'),index=False)
        except Exception as err: print(key,'skipped',repr(err)[:90],flush=True)
    print(label,'attempts',min(maximum,calls),'frames',len(results),flush=True)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--mode',choices=['select','test','all'],default='all')
    p.add_argument('--maximum',type=int,default=30)
    opt=p.parse_args()
    for label in ['d54','gct','rl']:
        if opt.mode!='test':select(label)
    if opt.mode!='select':
        for label in ['d54','gct','rl']:test(label,opt.maximum)
