"""Check long trails against known distant bodies, then predict independent nights."""
from decam_fragmentlink import *
from canfind_profile import profile
from known import Catalog
from decam_colorcheck import screen
import decam_angularneighbors as nb
def analyze(w,ex,cat):
    d=pd.read_csv(w/'rates.csv')
    b=d[(d.rate_loss<2.8)&(d.sig>4)&(d.smooth<3.4)&(d.spread<1.35)]
    if not len(b):return []
    m=pd.read_csv(w/'measure.csv.gz')
    x=timed(m[m.exposure.isin(ex.exposure)],ex)
    width=ex.set_index('exposure').fwhm
    groups=[]
    for r in b.itertuples():
        z=x[x.objectid.isin(r.ids.split())].copy()
        h=z.fwhm/width.reindex(z.exposure).to_numpy()
        good=h.between(.48,1.85)
        # Test all positions for a common identity using the first observation as the anchor.
        k=screen(z.assign(objectid='trail'),{'trail'},cat).iloc[0]
        print(w.name,r.k,'length',len(z),'width',sum(good),'median',round(h.median(),3),'nearest',k['name'],round(k.rough,2),'worst',round(k.worst,3),flush=True)
        if k.worst<1.5 or sum(good)<.55*len(z):continue
        dest=w/('track-'+str(r.k))
        dest.mkdir(exist_ok=True)
        z.to_csv(dest/'motion.csv',index=False)
        family=profile(z,nr=525,nv=27)
        if not len(family):continue
        u=family[family.delta<9]
        if u.chi.min()>max(48.,len(z)*4):continue
        print('range',np.round([u.r.min(),u.r.max(),u.H.min(),u.H.max(),u.chi.min()],3),flush=True)
        u.iloc[::max(1,len(u)//470)].to_csv(dest/'family.csv',index=False)
        y=nb.plan(dest,ex)
        y=y[~y.night.isin((z.mjd-.6).astype(int))]
        if not len(y):continue
        y.to_csv(dest/'plan.csv',index=False)
        groups.append((dest,y))
    return groups
def fetch(w,groups):
    if not groups:return
    # Combine small nearby cones, keeping a separate region per track and night.
    parts=[nb.query(y).split('where (')[1].split(') and deltamjd')[0] for p,y in groups]
    q=nb.query(groups[0][1])
    sql=q[:q.index('where (')]+'where ('+' or '.join(parts)+q[q.index(') and deltamjd'):]
    if len(sql)>6500 and len(groups)>1:
        for p,y in groups:fetch(p,[(p,y)])
        return
    dest=w/'others.csv.gz'
    if not dest.exists():
        if (ROOT/'halt').exists() or (store/'stop').exists():raise SystemExit
        raw=nsc(sql,timeout=222)
        if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=25000:raise ValueError(raw[:100])
        write(dest,raw)
        time.sleep(91)
    d=pd.read_csv(dest)
    targets=[]
    for p,y in groups:
        b=nb.match(p,d)
        if len(b):targets.append(b[b.ratio<3.75].head(45).assign(group=p.name))
    if not targets:return
    a=pd.concat(targets).sort_values('ratio').drop_duplicates('id').head(136)
    if not len(a):return
    out=w/'nearby'
    out.mkdir(exist_ok=True)
    a.to_csv(out/'targets.csv',index=False)
    if (ROOT/'halt').exists() or (store/'stop').exists():raise SystemExit
    new=not (out/'measure.csv.gz').exists()
    if measure(a,out) is None:raise SystemExit
    if new:time.sleep(98)
def follow(minutes=121):
    ex=all_visits()
    cat=Catalog()
    end=time.monotonic()+minutes*60
    while True:
        for f in sorted(store.glob('*/rates.csv')):
            if (ROOT/'halt').exists() or (store/'stop').exists():return
            w=f.parent
            if (w/'followed').exists():continue
            fetch(w,analyze(w,ex,cat))
            (w/'followed').touch()
        if time.monotonic()>end:return
        time.sleep(34)
if __name__=='__main__':follow()
