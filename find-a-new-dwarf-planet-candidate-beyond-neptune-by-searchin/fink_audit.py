"""Restore omitted detections with the same station and label for Fink links."""
import time,argparse,json
import numpy as np,pandas as pd
from functools import lru_cache
from sky import DATA,vec,norm,AS,rows,elements
from bridge import keys
from quick import Rapid
from fink_archive import ROOT
from fink_follow import sample,pack
from fink_orbits import obs
from refit import makefit
from verify_visits import residual
from known import Catalog

@lru_cache(None)
def source():
    raw=rows()
    order=np.argsort(raw['name'],kind='stable')
    labels=raw['name'][order]
    return raw,order,labels,sample(),np.load(ROOT/'obsid.npy')

def expand(row):
    raw,order,labels,d,ix=source()
    i=int(row.i)
    start=d.start.iat[i]
    train=ix[start:start+d.n.iat[i]]
    hold=np.asarray(json.loads(row.more),int)
    data=np.r_[train,hold]
    add=[]
    for p in data:
        name=raw[p]['name']
        q=order[labels.searchsorted(name):labels.searchsorted(name,side='right')]
        m=raw[q]
        ok=(m['code']==raw[p]['code'])&(abs(m['mjd']-raw[p]['mjd'])<90)
        add.extend(q[ok].tolist())
    return train,hold,np.setdiff1d(add,data)

def solve(base,rapid,cat):
    raw=source()[0]
    d=pd.read_csv(base/'fitted.csv',dtype={'code':str,'name':str,'label':str},keep_default_na=False)
    result=[]
    if len(d):
        alerts=pd.read_csv(base/'alerts.csv')
        allobs=obs(alerts)
    for i,r in d.iterrows():
        tr,hold,add=expand(r)
        ai=[int(r.j),int(r.k)]
        train=np.r_[raw[tr],allobs[ai]]
        test=raw[hold]
        extra=raw[add]
        st=r[keys].values.astype(float)
        out=dict(seed=r.seed,old=r.label,other=r['name'],j=ai[0],k=ai[1],
                 id1=int(alerts.diaSourceId.iat[ai[0]]),id2=int(alerts.diaSourceId.iat[ai[1]]),
                 gap=r.gap,H=r.H,preheld=r.held,nextra=len(add),maxextra=0.,status='pending')
        result.append(out)
        try:
            if len(add):
                m,_=pack(extra)
                sep=norm(rapid.evaluate(np.ascontiguousarray(st),r.epoch,m)[:,:,0])
                out['maxextra']=sep.max()
                if sep.max()>2:
                    out['status']='conflict'
                    continue
            # Recover the original training-only fit. Refit all reported
            # same-label measurements independently of the fast integrator.
            seed=pd.read_csv(base/'archive.csv',skiprows=range(1,int(r.source)+1),nrows=1).iloc[0]
            fit=makefit(train,r.epoch,seed[keys].values.astype(float))
            err=residual(fit,test)
            full=np.r_[train,test,extra]
            final=makefit(full,r.epoch,st)
            el=elements(final.state)
            out.update(joint=final.rms,held=np.mean(err*err)**.5,n=len(full),span=np.ptp(full['mjd']),
                       nights=len(np.unique(full['mjd'].astype(int))),**el,epoch=final.epoch,
                       **dict(zip(keys,final.state)))
            ok=el['a']>0 and el['r']>27 and final.rms<.3 and out['held']<.6
            out['status']='fit' if ok else 'miss'
            if ok:
                v=train[-1]
                near=cat.near(v['mjd'],'X05',v['ra'],v['dec'],1)
                out.update(known=near[0][0],separation=near[0][1])
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as e:
            out['status']='numerical'
    df=pd.DataFrame(result)
    if len(df):
        print(time.ctime(),base.name,len(df),df.status.value_counts().to_dict(),flush=True)
        ok=df[df.status=='fit']
        if len(ok):
            print(ok[['seed','old','other','id1','id2','gap','joint','held','q','inc','H','known','separation']].head(8).round(4).to_string(index=False),flush=True)
    else:df=pd.DataFrame(columns=['seed','status'])
    df.to_csv(base/'audit.csv',index=False)

def watch(wait):
    end=time.monotonic()+wait
    rapid=Rapid(16.,'finkaudit')
    cat=Catalog()
    failed=set()
    while True:
        for p in sorted(ROOT.glob('cone*/verified.json')):
            base=p.parent
            if base in failed or (base/'audit.csv').exists() or not (base/'fitted.csv').exists():continue
            try:solve(base,rapid,cat)
            except Exception as e:
                print('error',base.name,repr(e)[:180],flush=True)
                failed.add(base)
        if time.monotonic()>=end:break
        time.sleep(45)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--wait',type=int,default=0)
    watch(p.parse_args().wait)
