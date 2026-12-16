"""Rejoin fragments split within a single night before testing angular acceleration."""
from decam_angularsingle import *
from canfind_validate import rate
from decam_colorblind import retrieve
from sky import basis
from canfind_profile import statecols
def clusters(d,z):
    for t in d.itertuples():
        a=z[(abs(z.mjd-t.mjd)<.34)&(z.deltamjd<.34)].copy()
        u=vec(t.ra,t.dec)
        dx=AS*(vec(a.ra,a.dec)-u)@basis(u)[:2].T
        dt=(a.mjd+.0007-t.mjd).to_numpy()*24
        a['resid']=norm(dx-dt[:,None]*np.array([t.vx,t.vy]))
        b=a[(a.resid<.85+abs(dt)*np.minimum(t.err,.38)*2.5)&(norm(dx)<24.7)].copy()
        if len(b)>1 and t.id in set(b.id):
            yield t,b.assign(seed=t.id)
def targets():
    d=pd.read_csv(singles/'selected.csv')
    a=d[(d.n>=5)|(d.hmax<5.8)]
    z=retrieve(a,singles/'close.csv.gz',.007)
    frames=[]
    for t,b in clusters(a,z):
        print(t.id,len(b),b.ndet.sum(),round(24*np.ptp(b.mjd.to_numpy()),2),flush=True)
        frames.append(b)
    return pd.concat(frames).drop_duplicates('id')
def live():
    p=singles/'stitch'
    p.mkdir(exist_ok=True)
    z=targets()
    print('needed',len(z),z.ndet.sum(),flush=True)
    if (ROOT/'halt').exists() or (work/'stop').exists():return
    for j in range(0,len(z),135):
        u=p/str(j)
        u.mkdir(exist_ok=True)
        fresh=not (u/'measure.csv.gz').exists()
        g=measure(z.iloc[j:j+135],u)
        if g is None:return
        if j+135<len(z) and fresh:time.sleep(90)
if __name__=='__main__':live()

def combine(base,ex,save=False):
    d=pd.read_csv(base/'selected.csv')
    d=d[(d.n>=5)|(d.hmax<5.8)]
    z=pd.read_csv(base/'close.csv.gz')
    raw=pd.concat([pd.read_csv(f) for f in (base/'stitch').glob('*/measure.csv.gz')]).drop_duplicates('measid')
    m=timed(raw[raw.exposure.isin(ex.exposure)],ex)
    seen=set()
    for t,b in clusters(d,z):
        if (seen&set(b.id)):continue
        seen.update(b.id)
        x=m[m.objectid.isin(b.id)].copy()
        if x.expnum.duplicated().any():
            u=vec(t.ra,t.dec)
            dx=AS*(vec(x.ra,x.dec)-u)@basis(u)[:2].T
            delta=24*(x.mjd-t.mjd).to_numpy()[:,None]*[t.vx,t.vy]
            x=x.assign(resid=norm(dx-delta)).sort_values('resid').drop_duplicates('expnum').sort_values('mjd')
        s=rate(x,ex.set_index('exposure'))
        if s is None:continue
        print(t.id,'positions',len(x),'span rate error rms loss',np.round([s[k] for k in ['span','vx','vy','err','rms','rate_loss']],4),flush=True)
        f=profile(x,nr=440,nv=19)
        if not len(f):continue
        r=f[f.delta<9]
        print('bound fit',np.round([f.chi.min(),f.rms.iloc[0],r.r.min(),r.r.max(),r.H.min(),r.H.max()],4),flush=True)
        if save:
            w=base/'stitch'/t.id
            w.mkdir(exist_ok=True)
            x.to_csv(w/'motion.csv',index=False)
            r.to_csv(w/'family.csv',index=False)
        yield t,x,r
