"""Link an independent slow DAD track to two other visits in arbitrary order."""
from collections import defaultdict
from pathlib import Path
import numpy as np,pandas as pd
from dad_tracks import base,sample
from fink_pairs import sample as archive
from pivot import Pivot,library
from sky import AS,vec,norm,basis,observer,SYSTEM
from ztf_extra import cols
from ztf_sparse import seasons
from survey_api import ROOT
import argparse,time


def current():
    # Use actual exposure dates to measure mean reflex motion and estimate
    # a loose range of distances compatible with gravitational binding.
    d=sample()
    u=pd.read_csv(base/'tracks.csv')
    oc=observer(d.mjd.to_numpy(),'W84')
    out=[]
    for k,q in d.groupby('key'):
        t=q.mjd.to_numpy()
        dt=(t-t.mean())*24
        d1=vec(q.ra,q.dec).mean(axis=0)
        b=basis(d1/norm(d1))[:2]
        v=dt/(dt@dt)
        west=-v@oc[q.index]@b.T*AS
        out.append(dict(key=k,refx=west[0],refy=west[1],lever=1/norm(v)))
    u=u.merge(pd.DataFrame(out),on='key')
    u['err']=np.hypot(np.maximum(.22,u.rms)/u.lever,.032)
    u['vx']=u.east
    u['vy']=u.north
    u['mag']=u.V
    u['hours']=u.span
    u['name']=u.movid
    u['code']='W84'
    u['n']=u.N
    dist=np.geomspace(26.,440.,500)
    vel=u[['east','north']].to_numpy()
    reflex=u[['refx','refy']].to_numpy()
    residual=norm(vel[:,None,:]-reflex[:,None,:]/dist[:,None])
    uncertainty=(4*u.err.to_numpy()[:,None]+1.16*np.sqrt(2*SYSTEM/dist)*AS/24/(dist-1))
    ok=residual<uncertainty
    u['rmin']=np.where(ok,dist,np.inf).min(axis=1)
    u['rmax']=np.where(ok,dist,0).max(axis=1)
    u['best']=dist[residual.argmin(axis=1)]
    u['Hbright']=u.V-10*np.log10(np.maximum(u.rmax,1))
    u['Hmid']=u.V-10*np.log10(u.best)
    u['itf']=u.key.isin(pd.read_csv(base/'overlap.csv').key)
    return u


def run(gap,focus=False):
    d=current()
    d.to_csv(base/'ranges.csv',index=False)
    new=d[(d.rmax>29)&(d.Hbright<7.4)&(d.rms<.48)].copy()
    print('plausible',len(new),'no archive match',sum(~new.itf),'bright',sum((~new.itf)&(new.Hmid<5.2)),flush=True)
    if focus:
        cat=pd.read_csv(base/'screen.csv')[['key','median']]
        new=new.merge(cat,on='key')
        new=new[(~new.itf)&new.mpcid.isna()&(new['median'].fillna(999)>5)].copy()
        print('unexplained DAD rows',len(new),flush=True)
    from fink_archive import ROOT as alert_cache
    alert_cache.mkdir(exist_ok=True,parents=True)
    old=archive()
    before=len(old)
    s=pd.concat([old,new],ignore_index=True)
    s['hours']=s.hours.clip(lower=.002)
    w=base/(('focus' if focus else 'links')+str(gap))
    w.mkdir(exist_ok=True)
    return match(w,s,before,gap)


def match(w,s,before,gap):
    s.to_csv(w/'sample.csv.gz',index=False)
    r=Pivot(s,maglim=6.5,gate=4.)
    r.fn=library()
    r.trials=0
    r.buffer=np.empty(120000,dtype='i8')
    reverse=defaultdict(list)
    candidates={}
    for j in range(before,len(s)):
        if j%100==0 and (ROOT/'halt').exists():return
        ids=r.pairs(j,gap)
        candidates[j]=ids
        for k in ids[ids<before]:reverse[k].append(j)
    print('endpoints',sum(len(x) for x in candidates.values()),'pivots',len(reverse),'old',before,flush=True)
    found=[]
    batches=[]
    saved=0
    names=['i','j','k','epoch','loss','sep','H']+cols+['seasons']
    def flush():
        nonlocal saved
        if found:
            path=w/f'part-{len(batches):04d}.csv.gz'
            pd.DataFrame(found,columns=names).to_csv(path,index=False)
            batches.append(path)
            saved+=len(found)
            found.clear()
    def add(j,left,right):
        for a in r.screen(j,left,right):
            tt=r.t[[a['i'],a['j'],a['k']]]
            a['seasons']=len(np.unique(seasons(tt,s.ra[j])))
            found.append(a)
    t=time.monotonic()
    for which,pairs in enumerate([candidates,reverse]):
        for pos,(j,h) in enumerate(sorted(pairs.items())):
            if pos%250==0:
                print('step',which,pos,'rows',saved+len(found),'trials',r.trials,'seconds',round(time.monotonic()-t,1),flush=True)
                if (ROOT/'halt').exists() or (base/'stop').exists():return
            ids=np.asarray(h)
            past=ids[r.t[ids]<r.t[j]]
            future=ids[r.t[ids]>r.t[j]]
            if which==0:add(j,past,future)
            else:
                # Count a pair with two DAD endpoints only once.
                a=r.pairs(j,gap)
                a=a[a<before]
                add(j,past,np.r_[future,a[r.t[a]>r.t[j]]])
                add(j,a[r.t[a]<r.t[j]],future)
            if len(found)>30000:flush()
    flush()
    path=w/'assembled.csv.gz'
    z=pd.concat([pd.read_csv(p) for p in batches],ignore_index=True) if batches else pd.DataFrame(columns=names)
    z.to_csv(path,index=False)
    path.replace(w/'links.csv.gz')
    for p in batches:p.unlink()
    print('trials',r.trials,'qualified',len(z),'counts',r.counts,flush=True)
    if len(z):
        h=z[z.seasons>=3]
        print('three seasons',len(h),'H under five',sum(h.H<5))
        print(h.nsmallest(8,'loss')[['i','j','k','H','loss','sep']].round(4).to_string(index=False))

    return z


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--gap',type=int,default=140)
    p.add_argument('--focus',action='store_true')
    a=p.parse_args()
    run(a.gap,a.focus)
