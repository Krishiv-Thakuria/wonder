"""Identify clustered ZTF paths and check each group against all the visits."""
import argparse,json,time
from pathlib import Path
import numpy as np,pandas as pd
from sky import vec,tdb,norm,AS,observer,elements
from known import Catalog
from proximity import state
from orbit import Fit
from ztf_sweep import fields,objects,path,root,dest
from ztf_tracks import site
from ztf_fit import data,fit,rms,predict


def folder(i,span=75):
    return root/(path(objects(*fields()[i])).name[:16]+'-'+str(span))


def identify(cat,d):
    j=int(np.argmax(d.support.to_numpy()))
    t=d.mjd.iloc[j]
    p=cat.approx(float(tdb(t)),observer(np.array([t]),site)[0])
    sep=norm(p-vec(d.ra.iloc[j],d.dec.iloc[j]))*AS
    rec={'nearest':cat.name[sep.argmin()],'approx':sep.min()}
    for k in np.flatnonzero(sep<600):
        f=Fit(d.mjd.values,site,d.ra.values,d.dec.values,.22,epoch=cat.t[k])
        u,_,_=f.evaluate(state(cat,k),f.t,f.obs)
        dist=norm(u-f.v)*AS
        if np.median(dist)<rec.get('catalog',np.inf):
            rec.update(nearest=cat.name[k],approx=sep[k],catalog=np.median(dist),
                       catmax=max(dist),inside=int(sum(dist<1.)))
    return rec


def test(d,a):
    t=a.mjd.values
    f=fit(d,limits=(min(t)-1,max(t)+1))
    e=elements(f.state)
    rec=dict(rms=f.rms,worst=max(norm(f.res)),**e)
    if not (e['a']>0 and e['q']>8 and f.rms<.45):return rec
    rec['epoch']=f.epoch
    rec.update(dict(zip(['x','y','z','vx','vy','vz'],f.state)))
    times,ix=np.unique(t,return_inverse=True)
    valid=np.min(abs(times[:,None]-d.mjd.values),axis=1)>.5
    rd,c,_=f.predict(times,site)
    v=vec(*rd.T)[ix]
    err=AS*norm(v-vec(a.ra,a.dec))
    scale=np.sqrt(np.maximum(0,np.linalg.eigvalsh(c)[:,1]))
    offset=abs(times-np.median(d.mjd))
    matched=valid[ix]&(err<1.5)
    loose=valid[ix]&(err<np.minimum(12.,np.hypot(1.5,scale[ix]*3.)))
    rec.update(precise=sum(valid&(scale<1.5)),additional=int(sum(matched)),
               other_year=int(sum(matched&(offset[ix]>190))),candidate_ids=' '.join(a.id[matched]),
               loose=int(sum(loose)),loose_ids=' '.join(a.id[loose][:30]))
    if len(d)>=5 and len(d)<=20 and d.mjd.astype(int).nunique()>=5:
        dt=d.mjd.values
        omitted=[]
        for k in range(len(d)):
            x=d[abs(dt-dt[k])>.45]
            if x.mjd.astype(int).nunique()<4:continue
            g=fit(x,f,(min(dt)-1,max(dt)+1))
            omitted.append(predict(g,d.iloc[[k]])[0][0])
        if omitted:rec['hold']=max(omitted)
    return rec


def examine(i,cat,span=75):
    w=folder(i,span)
    s=json.loads((w/'run.json').read_text())
    if not s['groups']:return []
    a=data(w)
    allrows=pd.read_csv(w/'sources.csv.gz',dtype={'id':str})
    ans=[]
    for k,d in a.groupby('group'):
        options=[('whole',d)]
        # A single false quartet can merge an unrelated point with
        # a much denser path. Remove one-vote points only for a second
        # trial, and retain every original trial for comparison.
        core=d[d.support>=2]
        if len(core)<len(d) and core.mjd.astype(int).nunique()>=4:
            options.append(('core',core))
        for version,x in options:
            r=dict(tile=i,group=k,selection=version,n=len(x),nights=x.mjd.astype(int).nunique(),span=np.ptp(x.mjd),
                   first=x.mjd.min(),last=x.mjd.max(),ids=' '.join(x.id),**identify(cat,x))
            try:r.update(test(x,allrows))
            except (ValueError,np.linalg.LinAlgError,OverflowError) as e:r['error']=str(e)[:90]
            ans.append(r)
    return ans


def run(minutes,max_tile=200):
    end=time.monotonic()+60*minutes
    cat=Catalog()
    dest.mkdir(exist_ok=True,parents=True)
    while True:
        for i in range(min(len(fields()),max_tile)):
            if (root/'stop').exists():return
            w=folder(i)
            result=w/'checked.json'
            if result.exists() or not (w/'run.json').exists():continue
            started=time.monotonic()
            items=examine(i,cat)
            result.with_suffix('.tmp').write_text(json.dumps(items,default=lambda v:v.item()))
            result.with_suffix('.tmp').replace(result)
            print('checked',i,'groups',len(items),'seconds',round(time.monotonic()-started,2),flush=True)
            for r in items:
                print(i,r['group'],r['n'],r['nights'],r['nearest'],round(r.get('catalog',999),3),
                      'r',round(r.get('r',0),2),'rms',round(r.get('rms',99),3),
                      'other',r.get('additional'),r.get('other_year'),'hold',r.get('hold'),flush=True)
        if time.monotonic()>=end:return
        time.sleep(35)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    p.add_argument('--stop',type=int,default=200)
    a=p.parse_args()
    run(a.minutes,a.stop)
