"""Blind orbital search in single-run Sloan detections and separate control check."""
from stripe_scan import folder,best,prepare,np,pd,ROOT,time,json,argparse,vec,norm,AS
from pan_closer import build as edge
from pan_search import coords,quartet,scan,groups,keys,trial,fitall,predict,match,inspect,Catalog,Fit
from sky import observer,tdb
from proximity import state

site='645'
out=folder/'search'


def controls(d,cat,ra,dec,radius):
    # The catalog is only used AFTER the blind test. Compare the full gravity
    # prediction to individual measured positions identified by a coarse pass.
    t=d.mjd.values
    v=vec(d.ra,d.dec)
    obs=observer(t,site)
    day=t.astype(int)
    results=[]
    for k in np.unique(day):
        j=np.flatnonzero(day==k)
        h=j[len(j)//2]
        pos=cat.approx(tdb(t[h]),obs[h])
        for idx in np.flatnonzero(AS*norm(pos-vec(ra,dec))<radius*3600+260):
            use=j[AS*norm(v[j]-pos[idx])<200.]
            if len(use):
                results.extend((idx,i) for i in use)
    if not results:return pd.DataFrame()
    z=pd.DataFrame(results,columns=['idx','i'])
    keep=[]
    for j,q in z.groupby('idx'):
        i=q.i.values
        f=Fit(t[i],site,d.ra.values[i],d.dec.values[i],.15,epoch=cat.t[j])
        xy=f.evaluate(state(cat,j),f.t,f.obs)[0]
        sep=AS*norm(xy-v[i])
        u=d.iloc[i].copy()
        u['sep']=sep
        u['name']=cat.name[j]
        keep.append(u[sep<2.])
    return pd.concat(keep,ignore_index=True)


def runone(path,lib,cat):
    rec=json.loads(path.read_text())
    i=rec['tile']
    field=(rec['ra'],rec['dec'],rec['radius'])
    w=out/f'{i:03d}'
    w.mkdir(exist_ok=True,parents=True)
    d=prepare(best(*field))
    assert len(d)==rec['kept']
    z=d[(d.v<12)&(d.err<.205)].reset_index(drop=True)
    t0=time.monotonic()
    print('field',i,'all',len(d),'initial',len(z),flush=True)
    f,g,p=lib
    center=field[:2]
    x,q,n=scan(f,z,center,126.,w,site)
    gr=groups(q,x)
    print('windows',i,n.tolist(),'groups',len(gr),flush=True)
    if len(gr):
        gr.to_csv(w/'groups.csv',index=False)
        v=x.iloc[q.member].reset_index(drop=True)
        v['group']=q.group
        v['support']=q.support
        v['r0']=1./q.g
        v.to_csv(w/'members.csv',index=False)
    a,c=trial(g,z,center,w/'part.tmp',gap=75.,span=2400.,minimum=.8,projection=lambda u,v:coords(u,v,site))
    if len(a):a=a[np.ptp(z.V.values[a[keys].values],axis=1)<1.35].reset_index(drop=True)
    b=fitall(z,a,center,station=site,minimum=34.) if len(a) else a
    print('edge',i,c.tolist(),'seeds',len(b),flush=True)
    stats=dict(tile=i,all=len(d),selected=len(z),windows=n.tolist(),groups=len(gr),edge=c.tolist(),
               seeds=len(b),hits=[0]*9,results=0,controls=0)
    if len(b):
        b['ids']=[' '.join(v) for v in z.id.to_numpy()[b[keys].values]]
        b.to_csv(w/'seeds.csv.gz',index=False)
        h,count=match(p,d,b,field,w,window=3500.,station=site,seeds=z)
        if len(h):
            h=h[h.sep<1.5].copy()
            stats['hits']=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
            h.to_csv(w/'hits.csv',index=False)
            if len(h):
                u=inspect(b,d,h,cat,site)
                stats['results']=len(u)
                if len(u):u.to_csv(w/'orbits.csv',index=False)
    control=controls(d,cat,*field)
    if len(control):
        control.to_csv(w/'controls.csv',index=False)
        stats['controls']=len(control)
        print(control.groupby('name').sep.agg(['size','median','max']).round(4).to_string(),flush=True)
    print('done',i,stats['hits'],stats['results'],stats['controls'],round(time.monotonic()-t0,2),flush=True)
    (w/'stats.json').write_text(json.dumps(stats))


def run(minutes):
    end=time.monotonic()+60*minutes
    lib=quartet(out),edge(out),predict(out)
    cat=Catalog()
    failed=set()
    while True:
        for p in sorted(folder.glob('???/stats.json')):
            if (out/p.parent.name/'stats.json').exists() or p in failed:continue
            if (ROOT/'halt').exists() or (folder/'stop').exists():return
            try:runone(p,lib,cat)
            except (RuntimeError,ValueError,np.linalg.LinAlgError) as e:
                print('failed',p.parent.name,repr(e)[:160],flush=True)
                failed.add(p)
        if time.monotonic()>end:break
        time.sleep(35)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    run(p.parse_args().minutes)
