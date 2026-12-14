"""Validate distinct multi-season Fink associations on independent image archives."""
from pathlib import Path
from contextlib import redirect_stdout
import time,argparse,json
import numpy as np,pandas as pd
from astropy.io import fits
from sky import DATA,rows,vec,lonlat,AS,norm,elements
from pixels import mad
from fink_archive import ROOT
from fink_audit import expand
from fink_orbits import obs
from refit import makefit
from season_veto import check
from survivor_refs import score
from second_stack import measure
from ps1 import footprints,retrieve
from alerts import get_stamp
from bridge import keys

def associations():
    for p in sorted(ROOT.glob('cone*/audit.csv'),key=lambda x:int(x.parent.name[4:].split('_')[0])):
        q=pd.read_csv(p)
        if not len(q):continue
        tab=q[(q.status=='fit')&(q.gap>140)]
        if not len(tab):continue
        base=p.parent
        d=pd.read_csv(base/'fitted.csv')
        a=pd.read_csv(base/'alerts.csv')
        for s in tab.itertuples():
            r=d[d.seed==s.seed].iloc[0]
            a1,a2,extra=expand(r)
            idx=np.r_[a1,a2,extra]
            raw=rows()[idx]
            ds=a.iloc[[int(r.j),int(r.k)]]
            allobs=np.r_[raw,obs(ds)]
            allobs.sort(order='mjd')
            if sum(np.diff(allobs['mjd'])>140)<2:continue
            stem=f'{p.parent.name}-{s.seed}'
            yield stem,base,raw,ds,allobs,r

def stamps(ids):
    out=[]
    for value in ids:
        for kind in ['Difference','Science','Template']:
            try:
                p=get_stamp(str(value),kind)
                im=fits.getdata(p).astype(float)
                y,x=np.indices(im.shape)
                r2=(x-(im.shape[1]-1)/2)**2+(y-(im.shape[0]-1)/2)**2
                sky=im[r2>64]
                noise=mad(sky)
                g=np.exp(-r2/(2*1.8**2))
                # Approximate central matched-filter amplitude. Correlated
                # resampling and centroiding preclude a formal S/N.
                signal=np.nansum(g*(im-np.nanmedian(sky)))/np.sqrt(np.sum(g*g))/noise
                out.append(dict(id=int(value),kind=kind,signal=signal,noise=noise))
            except Exception as e:print('cutout unavailable',value,kind,type(e).__name__,flush=True)
    return pd.DataFrame(out)

def images(f,dest,n=48):
    d=footprints(f,dest)
    d=d[d.badflag==0].copy()
    d['priority']=d['filter'].map({'r':1,'i':1,'g':2,'z':3,'y':4}).fillna(5)
    d=d.sort_values(['priority','sigmax','mjd'])
    d['repeat']=d.groupby(d.mjd.astype(int)).cumcount()
    d=d.sort_values(['repeat','priority','sigmax','mjd']).head(n)
    d.to_csv(dest/'requested.csv',index=False)
    print('requesting',len(d),flush=True)
    for j,r in enumerate(d.itertuples()):
        try:retrieve(r,320,dest)
        except Exception as exc:
            print('skip',j,type(exc).__name__,flush=True)
            time.sleep(5)
        if j%10==9:print('retrieval',j+1,flush=True)
    measure(f,d,dest,'images',np.linspace(-3.,3.,241),
            {'g':23.5,'r':22.7,'i':22.4,'z':22.3,'y':22.25})

def inspect(case,images_only=False):
    stem,base,raw,ds,a,r=case
    dest=base/stem
    dest.mkdir(exist_ok=True)
    start=r[keys].to_numpy(float)
    f=makefit(a,r.epoch,start)
    print(stem,'visits',len(a),'arc',round(np.ptp(a['mjd']),3),'RMS',f.rms,
          'H proxy',r.H,flush=True)
    if not images_only:
        x=pd.DataFrame(check(('fink',int(r.seed),a,r.epoch,start)))
        x.to_csv(dest/'omissions.csv',index=False)
        print('omissions',x[['rms','sigma','bound']].round(4).to_string(index=False),flush=True)
        stats=[]
        for name in np.unique(raw['name']):
            m=raw[raw['name']==name]
            u=vec(m['ra'],m['dec'])
            xy=lonlat(u.mean(axis=0))
            tag='fink-old-'+str(m['line'][0])
            rec=dict(name=name.decode().strip(),site=m['code'][0].decode(),points=len(m),
                     ra=xy[0],dec=xy[1],motion=norm(u[0]-u[-1])*AS)
            try:rec.update(score(tag,xy))
            except Exception as exc:
                print('unavailable',tag,type(exc).__name__,flush=True)
                time.sleep(5)
            stats.append(rec)
        b=pd.DataFrame(stats)
        b.to_csv(dest/'reference.csv',index=False)
        print(b.round(4).to_string(index=False),flush=True)
        v=stamps(ds.diaSourceId)
        v.to_csv(dest/'cutouts.csv',index=False)
        print(v.round(3).to_string(index=False),flush=True)
        (dest/'diagnosed').touch()
    if images_only:images(f,dest)

def watch(minutes=0,limit=12,mode='both'):
    end=time.monotonic()+minutes*60
    first=True
    tried=set()
    while first or time.monotonic()<end:
        first=False
        queue=list(associations())
        for ix,case in enumerate(queue):
            stem,base=case[:2]
            dest=base/stem
            dest.mkdir(exist_ok=True)
            for stage in ['checks','ps1']:
                if mode not in ['both',stage]:continue
                if stage=='ps1' and ix>=limit:continue
                if (stem,stage) in tried:continue
                marker=dest/('diagnosed' if stage=='checks' else 'images.csv')
                if marker.exists():continue
                if minutes and time.monotonic()>end:return
                tried.add((stem,stage))
                print(time.ctime(),stem,stage,flush=True)
                try:
                    with (dest/(stage+'.log')).open('w') as fp,redirect_stdout(fp):
                        inspect(case,images_only=stage=='ps1')
                except Exception as exc:print('error',stem,stage,repr(exc)[:120],flush=True)
        if time.monotonic()<end:time.sleep(70)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0)
    p.add_argument('--limit',type=int,default=12)
    p.add_argument('--mode',choices=['both','checks','ps1'],default='both')
    a=p.parse_args()
    watch(a.minutes,a.limit,a.mode)
