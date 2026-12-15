"""Test short-window and multi-season motion on dated DELVE DR2 singletons."""
from delve_single import *
from north_search import isolated,keys,window,quartet,groups,coordinates,nearer,trial,fitall,match,predictor
from four_years import build,solve,seasons
from known import Catalog
from pan_search import inspect
from hashlib import sha256
import json
where=dest/'links'
site='W84'
def available(i):
    q=sql(*list(fields())[i],condition())
    return (dest/(sha256(q.encode()).hexdigest()[:20]+'.csv.gz')).exists()
def sample(q,cap):
    d=q[(q['flags']==0)&(q.b_image>.57*q.a_image)&(q.magerr_psf<.16)&q.V.between(16.2,23.55)&(q.extended_class<=1)].copy()
    d=isolated(d)
    d['rank']=d.V+8*d.magerr_psf+1.-d.b_image/d.a_image
    d['row']=d.groupby('year')['rank'].rank(method='first')
    return d.nsmallest(cap,'row').sort_values(['mjd','ra','id']).reset_index(drop=True)
def search(i,lib,cat,reader=read,locations=fields,folder=where):
    w=folder/f'{i:03d}'
    w.mkdir(exist_ok=True,parents=True)
    field=list(locations())[i]
    center=field[:2]
    q=reader(i)
    q['year']=seasons(q.mjd.values,center[0])
    d=sample(q,9600)
    stats=dict(i=i,n=len(q),selected=len(d),years=d.year.nunique(),window=[],groups=0,counts=[],refined=0,tests=0,hits=[0]*9,results=0)
    print('start',i,len(q),len(d),d.groupby('year').size().to_dict(),flush=True)
    if len(d)<4 or d.mjd.astype(int).nunique()<3:return stats
    v,a,n=window(lib[0],d,center,104,w,site)
    stats['window']=n.tolist()
    if len(a):
        b=groups(a,v)
        stats['groups']=len(b)
        v.iloc[a.member].reset_index(drop=True).assign(group=a.group,r0=1./a.g).to_csv(w/'members.csv',index=False)
        b.to_csv(w/'groups.csv',index=False)
        print('in season',len(b),b.head(3).round(3).to_dict('records'),flush=True)
    if d.year.nunique()<3:return stats
    z,n=trial(lib[1],d,center,w/'trials.tmp',gap=55.,span=3110.,minimum=.83,projection=coordinates)
    stats['counts']=n.tolist()
    if len(z):
        z=z[np.ptp(d.V.to_numpy()[z[keys].values],axis=1)<1.12].reset_index(drop=True)
    a=fitall(d,z,center,station=site,minimum=34.) if len(z) else z
    stats['refined']=len(a)
    if len(a):
        a['ids']=[' '.join(row) for row in d.id.to_numpy()[a[keys].values]]
        a.to_csv(w/'seeds.csv.gz',index=False)
        h,c=match(lib[2],q,a,field,w,window=3170.,station=site,seeds=d)
        stats['tests']=int(c[1])
        if len(h):
            h=h[h.sep<1.24]
            stats['hits']=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
            h.to_csv(w/'hits.csv',index=False)
            if stats['hits'][0]:
                t=inspect(a,q,h,cat,site=site)
                if len(t):
                    stats['results']=len(t)
                    t.to_csv(w/'orbits.csv',index=False)
                    q[q.id.isin(' '.join(t.ids).split())].to_csv(w/'positions.csv',index=False)
    if d.year.nunique()>=4:
        f=w/'years'
        f.mkdir(exist_ok=True)
        stats['years4']=solve(lib[3],lib[2],cat,sample(q,4150),q,field,f,54.)
    return stats
def go(minutes,folder=where,reader=read,locations=fields,ready=available):
    end=time.monotonic()+60*minutes
    folder.mkdir(exist_ok=True,parents=True)
    lib=[quartet(folder),nearer(folder),predictor(folder),build(folder)]
    cat=Catalog()
    while True:
        for i,p in enumerate(locations()):
            if (ROOT/'halt').exists() or (dest/'stop').exists():return
            flag=folder/f'{i:03d}'/'summary.json'
            if flag.exists() or not ready(i):continue
            stats=search(i,lib,cat,reader,locations,folder)
            print('stats',stats,flush=True)
            flag.write_text(json.dumps(stats,default=int))
        if time.monotonic()>end:return
        time.sleep(39)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    go(p.parse_args().minutes)
