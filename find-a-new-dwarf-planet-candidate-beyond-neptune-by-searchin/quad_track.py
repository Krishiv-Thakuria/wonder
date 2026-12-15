"""Find repetitions of a slow three-date motion at other exposure times."""
from quad_2013 import *
from arc_nodes import Arc,limited
from orbit import Fit
from known import Catalog
from sky import elements
from ztf_extra import cols

def support(a,i,k,g,minimum=6):
    times=a.time
    t=(times-times[i])/(times[k]-times[i])
    x=a.x-a.x[i]-t[:,None]*(a.x[k]-a.x[i])
    q=a.q-a.q[i]-t[:,None]*(a.q[k]-a.q[i])
    near=abs(a.V-.5*(a.V[i]+a.V[k]))<.88
    for tol in (.78,.52,.46):
        err=norm(x+q*g)
        inside=np.flatnonzero(near&(err<tol))
        if len(inside)<minimum:return
        ix=inside[np.argsort(err[inside])]
        sel=ix[np.unique(times[ix],return_index=True)[1]]
        if len(sel)<minimum or len(np.unique(a.utc[sel].astype(int)))<3:return
        g=np.clip(-np.sum(x[sel]*q[sel])/max(1.e-9,np.sum(q[sel]*q[sel])),1/500,1/27)
    return tuple(sel),1/g

def fit(d,r0):
    f=Fit(d.mjd,site,d.ra,d.dec,.14,limits=(56392.,56406.))
    return limited(f,f.initial(r0),.0011)

def visit(d,center,cat,minimum=6):
    a=Arc(d,site,center)
    hits={}
    for i,j,k,z,l in a.triples(2,3,lo=28,hi=410,rad=.55):
        for ix,b in enumerate(i):
            h=support(a,b,k[ix],z[ix],minimum)
            if h is None:continue
            key,r=h
            if key not in hits:hits[key]=r
    obs=[]
    out=[]
    used=[]
    for ids,r in sorted(hits.items(),key=lambda x:-len(x[0])):
        if any(len(set(ids)&other)>=min(5,len(ids)*.72) for other in used):continue
        q=d.iloc[list(ids)]
        try:
            g=fit(q,r)
            el=elements(g.state)
        except (ValueError,np.linalg.LinAlgError):continue
        if g.rms>.17 or norm(g.res).max()>.46 or el['a']<=0 or el['q']<6 or el['r']<28:continue
        used.append(set(ids))
        ref=q.iloc[len(q)//2]
        name,gap=cat.near(ref.mjd,site,ref.ra,ref.dec,1)[0]
        j=len(out)
        v=q.V.median()
        rec=dict(case=j,n=len(q),nights=q.mjd.astype(int).nunique(),span=np.ptp(q.mjd),
                 V=v,H=v-10*np.log10(el['r']),r0=r,rms=g.rms,epoch=g.epoch,near=name,gap=gap,
                 **el,**dict(zip(cols,g.state)))
        out.append(rec)
        obs.append(q.assign(case=j,residual=norm(g.res)))
        print('track',j,len(q),rec['nights'],round(rec['r'],2),round(rec['H'],2),round(g.rms,3),name,gap,flush=True)
    return a.count.tolist(),len(hits),out,obs

def run(tile,cat):
    w=root/f'{tile:03d}'
    w.mkdir(exist_ok=True)
    d=prepare(get(tile))
    print('begin',tile,len(d),flush=True)
    n,nh,f,b=visit(d,list(centers())[tile][:2],cat)
    if f:
        pd.DataFrame(f).to_csv(w/'fits.csv',index=False)
        pd.concat(b,ignore_index=True).to_csv(w/'used.csv',index=False)
    stats=dict(tile=tile,n=len(d),trials=n,groups=nh,passed=len(f))
    print(stats,flush=True)
    (w/'summary.json').write_text(json.dumps(stats))

def control():
    d=pd.read_csv('measurements/ND497-cones.csv')
    d=d[d.mid.between(56398.,56402.)].copy()
    d['V']=d.mag_auto+.31
    d['mjd']=d.mid
    d=d.sort_values('mjd').reset_index(drop=True)
    n,h,o,b=visit(d,(315.04,-17.85),Catalog())
    print('test',len(d),n,h,len(o),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--control',action='store_true')
    p.add_argument('--minutes',type=float,default=0)
    args=p.parse_args()
    if args.control:control()
    else:
        end=time.monotonic()+args.minutes*60
        cat=Catalog()
        while True:
            for f in sorted(root.glob('*.json')):
                if (ROOT/'halt').exists() or (root/'stop').exists():raise SystemExit
                if (root/f.stem/'summary.json').exists():continue
                run(int(f.stem),cat)
            if time.monotonic()>=end:break
            time.sleep(38)
