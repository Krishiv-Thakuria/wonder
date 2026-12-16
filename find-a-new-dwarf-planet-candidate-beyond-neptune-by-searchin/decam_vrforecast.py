"""Nominate unused images for previously unmatched sequences of VR detections."""
from decam_vrcheck import *
from season_fifth import predict
from canfind_profile import statecols
from decam_colorblind import retrieve
from decam_colortest import colors
from sky import unit
from pathlib import Path
import hashlib

def tracks(p):
    a=pd.read_csv(p/'solutions.csv')
    x=pd.read_csv(p/'points.csv.gz')
    seen=set()
    for u in a[(a.known==0)&(a.chi<36)&(a.Hmin<6.42)&(a.rms<.185)].sort_values(['n','days'],ascending=False).itertuples():
        ids=u.ids.split()
        if seen&set(ids):continue
        seen.update(ids)
        yield ids[0],x[x.objectid.isin(ids)].sort_values('mjd')

def forecast(p,ex):
    selection=[]
    for k,x in tracks(p):
        if stop():return
        w=p/('arc-'+k)
        w.mkdir(exist_ok=True)
        x.to_csv(w/'motion.csv',index=False)
        a=profile(x,nr=826,nv=27)
        a=a[a.delta<12]
        s=a.iloc[np.linspace(0,len(a)-1,min(670,len(a)),dtype=int)]
        s.to_csv(w/'family.csv',index=False)
        b=ex[(abs(ex.mjd-x.mjd.mean())<105)&~ex.expnum.isin(x.expnum)&(AS*norm(vec(ex.ra,ex.dec)-vec(x.ra.mean(),x.dec.mean()))<5*3600)].copy()
        if not len(b):continue
        t=b.mjd.to_numpy()+b.exptime.to_numpy()/172800.
        u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iat[0],observer(t,'W84'))[0]
        c=unit(u.mean(axis=0))
        b['lon'],b['lat']=lonlat(c)
        b['radius']=AS*norm(u-c).max(axis=0)+2.8
        b['sep']=AS*norm(c-vec(b.ra,b.dec))/3600.
        b['margin']=b.depth95+b['filter'].str.lower().map(colors)-x.V.median()
        b['gap']=np.min(abs(x.mjd.to_numpy()[:,None]-t),axis=0)
        b['mid']=t
        b['night']=(t-.6).astype(int)
        b['key']=k
        b['V']=x.V.median()
        b=b[(b.sep<1.10)&(b.margin>-.9)&(b.radius<240.)]
        if not len(b):continue
        print(p.name,k,len(x),len(b),b.night.nunique(),sum(b.gap>.7),round(b.gap.max(),1),flush=True)
        selection.append(b)
    if selection:
        z=pd.concat(selection,ignore_index=True)
        z.to_csv(p/'plan.csv.gz',index=False)
        return z

def centers(d):
    pts=[]
    for (k,n),b in d.groupby(['key','night']):
        u=vec(b.lon,b.lat)
        center=unit(u.mean(axis=0))
        a,q=lonlat(center)
        radius=max(AS*norm(u-center)+b.radius.to_numpy())+2.
        pts.append(dict(key=k,night=n,ra=a,dec=q,radius=radius,gap=b.gap.max(),margin=b.margin.max()))
    return pd.DataFrame(pts)

def query(p,plan):
    t=centers(plan)
    t['priority']=np.log1p(t.gap)*.7-t.radius*.023+t.margin
    for low,high,limit in [(0,15,40),(15,50,26),(50,100,12),(100,190,5)]:
        a=t[(t.radius>low)&(t.radius<=high)].sort_values('priority',ascending=False)
        for j in range(0,len(a),limit):
            if stop():return
            g=a.iloc[j:j+limit]
            radius=g.radius.max()/3600.
            if radius>.03 and g.gap.max()<1.:continue
            key=hashlib.sha256(g.to_csv(index=False).encode()).hexdigest()[:12]
            f=p/f'cone-{key}.csv.gz'
            fresh=not f.exists()
            if fresh:print('request',p.name,len(g),round(radius*3600,1),flush=True)
            d=retrieve(g,f,radius)
            if fresh:time.sleep(117)

def score(p):
    files=list(p.glob('cone-*.csv.gz'))
    if not files:return
    z=pd.concat([pd.read_csv(f) for f in files],ignore_index=True).drop_duplicates('id')
    d=pd.read_csv(p/'plan.csv.gz')
    counts=[]
    for k,x in d.groupby('key'):
        w=p/('arc-'+k)
        use=z[(z.deltamjd<.4)&~z.id.isin(pd.read_csv(w/'motion.csv').objectid)]
        ix,iy=np.where(abs(use.mjd.to_numpy()[:,None]-x.mjd.to_numpy())<.008)
        if not len(ix):continue
        gap=AS*norm(vec(use.ra,use.dec)[ix]-vec(x.lon,x.lat)[iy])
        ok=gap<x.radius.to_numpy()[iy]
        ix,iy=ix[ok],iy[ok]
        if not len(ix):continue
        v=use.iloc[ix].copy()
        v['mid']=v.mjd+x.exptime.to_numpy()[iy]/172800.
        s=pd.read_csv(w/'family.csv')
        t=v.mid.to_numpy()
        u=predict(s[statecols].to_numpy(),tdb(t)-s.epoch.iat[0],observer(t,'W84'))[0]
        miss=AS*norm(u-vec(v.ra,v.dec))
        v['miss']=miss.min(axis=0)
        v['key']=k
        v['gap']=x.gap.to_numpy()[iy]
        v['H']=s.H.to_numpy()[miss.argmin(axis=0)]
        v=v.sort_values('miss').drop_duplicates('id')
        if len(v):counts.append(v[v.miss<1.15])
    if not counts:return
    z=pd.concat(counts,ignore_index=True)
    if not len(z):return
    z.to_csv(p/'matches.csv',index=False)
    return z

def run(minutes=144):
    end=time.monotonic()+minutes*60
    ex=all_visits()
    while time.monotonic()<end and not stop():
        for f in sorted(root.glob('*/solutions.csv')):
            p=f.parent
            if stop():return
            if (p/'queried').exists():continue
            a=forecast(p,ex)
            if a is not None:
                query(p,a)
                b=score(p)
                if b is not None:
                    print(p.name,len(b),'matches',b[['key','id','gap','miss','H']].head(9).round(3).to_string(index=False),flush=True)
            if not stop():(p/'queried').touch()
        time.sleep(67)
if __name__=='__main__':run()
