"""Restore all within-night samples after searching only cross-night triples."""
from rubin_between import *
from arc_nodes import limited
from orbit import Fit
from known import Catalog
from sky import elements
from rubin_link import cols

def predict(a,b,z):
    # Index nearly equivalent solutions by their sky positions at three
    # times. Keep the widest parallax baseline in each half-arcsec cell.
    i,j,k=z[:,:3].astype(int).T
    g=z[:,3:4]
    p=a.x[i]+a.q[i]*g
    v=(a.x[k]+a.q[k]*g-p)/(a.time[k]-a.time[i])[:,None]
    key=[]
    for t in (61090.2,61094.2,61097.2):
        n=np.argmin(abs(b.time-t))
        key.append(p+v*(b.time[n]-a.time[i])[:,None]-g*b.q[n])
    rank=np.argsort(-z[:,4])
    _,idx=np.unique(np.rint(np.column_stack(key)[rank]*2.).astype(int),axis=0,return_index=True)
    use=rank[idx]
    print('three positions',len(i),'cells',len(use),flush=True)
    mag=np.median(a.V[z[:,:3].astype(int)],axis=1)
    for off in range(0,len(use),500):
        h=use[off:off+500]
        trees=[[] for _ in h]
        for day,tids in b.groups.items():
            t0=tids[len(tids)//2]
            span=np.max(abs(b.time[tids]-b.time[t0]))
            target=p[h]+v[h]*(b.time[t0]-a.time[i[h]])[:,None]-g[h]*b.q[t0]
            # The projection term depends on the source location.
            target=(target-g[h]*b.x[t0]*b.O[t0,2])/(1-g[h]*b.O[t0,2])
            radius=1.25+span*(norm(v[h])+.019*AS*g[h,0])
            near=b.trees[day].query_ball_point(target,radius)
            if not any(near):continue
            row=np.repeat(np.arange(len(h)),list(map(len,near)))
            l=h[row]
            m=tids[np.concatenate([v for v in near if len(v)])]
            delta=b.x[m]+b.q[m]*g[l]-p[l]-v[l]*(b.time[m]-a.time[i[l]])[:,None]
            err=norm(delta)
            keep=(err<.74)&(abs(b.V[m]-mag[l])<1.14)
            for r,u,e in zip(row[keep],m[keep],err[keep]):
                trees[r].append((e,u))
        for l,items in zip(h,trees):
            if len(items)<5:continue
            seen=set()
            ids=[]
            for error,r in sorted(items):
                if b.utc[r] in seen:continue
                seen.add(b.utc[r])
                ids.append(r)
            if len(ids)<5:continue
            vals,ct=np.unique(b.utc[ids].astype(int),return_counts=True)
            if len(ct)<3:continue
            yield tuple(sorted(ids)),1/g[l,0],len(ct)

def solve(b,ids,r0):
    q=b.d.iloc[list(ids)]
    g=Fit(q.mjd,'X05',q.ra,q.dec,.14,limits=(61080.,61110.))
    f=limited(g,g.initial(r0),sigma=.00115)
    return f,elements(f.state)

def prefit(y,key):
    # Eliminate both intercepts and both proper motions, then solve
    # the remaining scalar equation for inverse barycentric depth.
    ids=np.asarray(key,dtype=int)
    t=y.time[ids]
    u=t-t.mean()
    x=y.x[ids]
    q=y.q[ids]
    ux=u@x/(u@u)
    uq=u@q/(u@u)
    x=x-x.mean(axis=0)-u[:,None]*ux
    q=q-q.mean(axis=0)-u[:,None]*uq
    z=np.clip(-np.sum(x*q)/np.maximum(1.e-12,np.sum(q*q)),1./550,1./27)
    err=norm(x+z*q)
    if np.mean(err**2)>.266**2 or max(err)>.93:return
    # Allow curvature, radial motion and a one-arcsecond velocity
    # uncertainty over the full extent of the arc at this stage.
    if norm(ux+z*uq)>AS*np.sqrt(2*SYSTEM*z)*z*1.16+1.0/np.ptp(u):return
    return 1/z

def trial(tile,mode='normal',minspan=2,maxspan=7,full=False):
    w,d,b=prep(tile,mode)
    x=lambda d: Arc(d.assign(mjd=d.utc),'X05',list(cones())[tile][:2])
    a=x(d)
    y=x(b)
    with np.load(w/f'triples-{minspan}-{maxspan}.npz') as f:
        assert np.array_equal(f['ids'],d.measurement_id)
        z=f['rows']
    if not full:w=w/"fast"
    w.mkdir(exist_ok=True)
    hits={}
    for key,r,n in predict(a,y,z):
        if key not in hits:hits[key]=(r,n)
    order=sorted(hits.items(),key=lambda x:(-x[1][1],-len(x[0])))
    print('distinct support',len(hits),flush=True)
    cat=Catalog()
    good=[]
    rows=[]
    obs=[]
    failed=[]
    nfit=0
    for h,(key,(r,n)) in enumerate(order):
        if (ROOT/'halt').exists() or (area/'stop').exists():return
        if any(len(set(key)&old)>=max(3,len(key)*.7) for old in good):continue
        if any(len(set(key)&old)>=max(5,len(key)*.93) for old in failed[-20:]):continue
        if not full and prefit(y,key) is None:continue
        nfit+=1
        try:
            g,el=solve(y,key,r)
        except (ValueError,np.linalg.LinAlgError):continue
        if g.rms>.20 or norm(g.res).max()>.59 or el['a']<=0 or el['q']<5 or el['r']<28.:
            if len(key)>12:failed.append(set(key))
            continue
        good.append(set(key))
        q=b.iloc[list(key)]
        ref=q.iloc[len(q)//2]
        name,sep=cat.near(ref.utc,'X05',ref.ra,ref.dec,1)[0]
        j=len(rows)
        V=q.V.median()
        rows.append(dict(tile=tile,case=j,n=len(q),days=n,span=np.ptp(q.utc),r0=r,epoch=g.epoch,rms=g.rms,
                 V=V,H=V-10*np.log10(el['r']),near=name,sep=sep,**el,**dict(zip(cols,g.state))))
        obs.append(q.assign(tile=tile,case=j,res=norm(g.res)))
        print('arc',tile,j,len(q),n,round(g.rms,3),round(el['r'],2),round(V,2),name,sep,flush=True)
    print('fit count',tile,nfit,'accepted',len(rows),flush=True)
    if rows:
        pd.DataFrame(rows).to_csv(w/'fits.csv',index=False)
        pd.concat(obs).to_csv(w/'used.csv.gz',index=False)
    (w/'examined.json').write_text(json.dumps(dict(groups=len(hits),tested=nfit,accepted=len(rows))))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tiles',type=int,nargs='*')
    p.add_argument('--full',action='store_true')
    a=p.parse_args()
    for k in a.tiles or range(9):
        if (ROOT/'halt').exists() or (area/'stop').exists():break
        trial(k,full=a.full)
