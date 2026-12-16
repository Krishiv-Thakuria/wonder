"""Form long trails from short groups and singletons before fitting the individual positions."""
from decam_fragments import *
from decam_colorid import measure
from decam_colortest import timed
from canfind_validate import rate
def daytime(a,ex):
    if not len(a):return a
    h=ex[abs(ex.mjd-a.mjd.median())<.6]
    if not len(h):return a.iloc[:0]
    t=h.mjd.to_numpy()
    m=a.mjd.to_numpy()
    j=np.clip(np.searchsorted(t,m),0,len(t)-1)
    j=np.where(abs(t[j]-m)<abs(t[j-1]-m),j,j-1)
    z=a[abs(t[j]-m)<.00005+.77*a.deltamjd].copy()
    z['mid']=z.mjd+h.exptime.to_numpy()[j[z.index]]/172800.
    mags=pd.DataFrame({k:z[k+'mag']+v for k,v in bands.items()})
    z['V']=mags.where(mags<29).median(axis=1)
    return z.sort_values(['mid','id']).drop_duplicates('id').reset_index(drop=True)
def links(z,sign=1):
    if len(z)<2:return []
    u=vec(z.ra,z.dec)
    t=24*z.mid.to_numpy()
    v=z.V.to_numpy()
    n=z.ndet.to_numpy()
    m=unit(u.mean(axis=0))
    axes=basis(m)[:2].T
    xy=AS*(u-m)@axes
    t0=np.mean(t)/24.
    ref=-sign*AS*(observer(np.array([t0+.002]),'W84')-observer(np.array([t0-.002]),'W84'))[0]@axes/.096
    tree=cKDTree(xy)
    i,j=tree.query_pairs(min(60.,6.8*np.ptp(t)+1.),output_type='ndarray').T
    keep=(t[j]-t[i]>.52)&(abs(v[j]-v[i])<1.)
    i=i[keep];j=j[keep]
    dt=t[j]-t[i]
    dx=xy[j]-xy[i]
    r=np.geomspace(29.,530.,73)
    esc=AS*np.sqrt(2*SYSTEM/r)/(r-1)/24
    ok=[]
    for k in range(0,len(i),1800):
        tx=dt[k:k+1800,None]
        rem=norm(dx[k:k+1800,None,:]-ref[None,None,:]*(tx/(r-.7))[:,:,None])-esc*tx
        ok.extend((rem.min(axis=1)<.75)&(norm(dx[k:k+1800])>1.04))
    if not len(ok):return []
    keep=np.asarray(ok)
    final={}
    for a,b in zip(i[keep],j[keep]):
        vel=(xy[b]-xy[a])/(t[b]-t[a])
        c=(xy[a]+xy[b])/2
        h=np.array(tree.query_ball_point(c,.6*norm(xy[b]-xy[a])+1.2))
        err=norm(xy[h]-xy[a]-(t[h]-t[a])[:,None]*vel)
        h=h[(err<.64)&(t[h]>t[a]-.10)&(t[h]<t[b]+.10)&(abs(v[h]-.5*(v[a]+v[b]))<.86)]
        if n[h].sum()<4 or len(h)<2:continue
        if len(h)<3 and min(n[h])<2 and n[h].sum()<6:continue
        if len(np.unique(t[h]))<len(h):continue
        ids=tuple(sorted(h))
        final[ids]=n[h].sum()+.5*np.ptp(t[h])-.6*np.ptp(v[h])
    # Retain the longest realization of each overlapping trail.
    keep=[]
    for k in sorted(final,key=lambda k:-final[k]):
        if not any(len(set(k)&set(b))>=.72*len(k) for b in keep):keep.append(k)
    return keep
def choose(w,ex):
    z=daytime(pd.read_csv(w/'raw.csv.gz'),ex)
    groups=links(z)
    print('stare',w.name,'entries',len(z),'trails',len(groups),'reversed',len(links(z,-1)),flush=True)
    if not groups:return
    picked=[]
    for k in groups:
        if len(set(picked)|set(k))>145:break
        picked.extend(k)
    if not picked:return
    h=z.iloc[sorted(set(picked))]
    d=pd.DataFrame([dict(ids=' '.join(z.id.iloc[list(k)]),n=z.ndet.iloc[list(k)].sum()) for k in groups if set(k)<=set(picked)])
    print('retrieve',len(h),'measurements',h.ndet.sum(),'trails',len(d),'max',d.n.max(),flush=True)
    d.to_csv(w/'groups.csv',index=False)
    return h
def assess(w,ex):
    d=pd.read_csv(w/'groups.csv')
    m=pd.read_csv(w/'measure.csv.gz')
    a=timed(m[m.exposure.isin(ex.exposure)],ex)
    idx=ex.set_index('exposure')
    rows=[]
    for k,r in d.iterrows():
        x=a[a.objectid.isin(r.ids.split())]
        if len(x)!=r.n or not x.expnum.is_unique:continue
        q=rate(x,idx)
        if q is None:continue
        rows.append(dict(k=k,ids=r.ids,**q))
    if not rows:return
    b=pd.DataFrame(rows)
    b.to_csv(w/'rates.csv',index=False)
    p=b[(b.rate_loss<2.8)&(b.sig>4)&(b.smooth<3.4)&(b.spread<1.35)]
    print('field',w.name,'full groups',len(b),'compatible',len(p),'width',p.width.sum(),flush=True)
    cols=['k','n','sig','smooth','span','width','V','vx','vy','lo','hi','hmin','hmax']
    if len(p):print(p[cols].round(3).head(18).to_string(index=False),flush=True)
    return p
def scan(minutes=100):
    ex=all_visits()
    end=time.monotonic()+minutes*60
    while True:
        for f in sorted(store.glob('*/raw.csv.gz')):
            if (ROOT/'halt').exists() or (store/'stop').exists():return
            w=f.parent
            if (w/'done').exists():continue
            h=choose(w,ex)
            if h is not None:
                new=not (w/'measure.csv.gz').exists()
                m=measure(h,w)
                if m is None:return
                assess(w,ex)
                if new:time.sleep(118)
            (w/'done').touch()
        if time.monotonic()>end:return
        time.sleep(40)
if __name__=='__main__':scan()
