"""Measure multi-visit support for Rubin triplets without using the broker groups."""
from rubin_triplets import *
from rubin_link import arc,cols,tdb,observer,elements
from known import Catalog
from scipy.spatial import cKDTree


def support(d,x,triplets):
    # Use the two extreme visits and the third visit's implied distance.
    # Evaluate apparent motion at all other exposures, even on the same night.
    t=x[:,0]
    xy=x[:,1:3]
    o=x[:,3:5]
    z=x[:,5]
    off=o-xy*z[:,None]
    idx=triplets[['i','j','k']].values
    k=triplets.z.to_numpy()
    i,j=idx[:,0],idx[:,2]
    dt=t[j]-t[i]
    start=xy[i]
    vel=(xy[j]-start)/dt[:,None]
    o0=off[i]
    rate=(off[j]-o0)/dt[:,None]
    mt=np.median(x[idx,-1],axis=1)
    matches={}
    for day,u in d.groupby(d.utc.astype(int)):
        # Use small time bins to limit the spatial search. Apply the exact
        # position model after the coarse circular screen.
        for _,q in u.groupby(np.floor(u.utc*72)):
            ids=q.index.to_numpy()
            now=ids[len(ids)//2]
            where=np.flatnonzero((t[now]>t[i]-.4)&(t[now]<t[j]+.4))
            if not len(where):continue
            h=(t[now]-t[i[where]])[:,None]
            mid=start[where]+h*vel[where]
            pred=mid+(o0[where]+rate[where]*h-o[now]+mid*z[now])/(k[where,None]-z[now])
            radius=1.0+200*np.ptp(q.utc)
            lists=cKDTree(xy[ids]).query_ball_point(pred,radius,return_sorted=False)
            lengths=np.fromiter(map(len,lists),int)
            if not lengths.sum():continue
            a=np.repeat(where,lengths)
            b=ids[np.concatenate([v for v in lists if v])]
            h=(t[b]-t[i[a]])[:,None]
            mid=start[a]+h*vel[a]
            p=mid+(o0[a]+rate[a]*h-o[b]+mid*z[b,None])/(k[a,None]-z[b,None])
            err=norm(p-xy[b])
            use=(err<.68)&(abs(x[b,-1]-mt[a])<1.1)
            for n,r,e in zip(a[use],b[use],err[use]):
                shared=matches.setdefault(n,{})
                if e<shared.get(t[r],(np.inf,-1))[0]:shared[t[r]]=(e,int(r))
    unique=set()
    for n,q in matches.items():
        if len(q)<6:continue
        ids=tuple(sorted(r for e,r in q.values()))
        day,cnt=np.unique(t[list(ids)].astype(int),return_counts=True)
        if len(day)<3 or sum(cnt>=2)<2:continue
        unique.add(ids)
    return sorted(unique,key=lambda y:(-len(y),y))


def solve(d,groups):
    cat=Catalog()
    keep=[]
    fitted=[]
    for g in groups:
        ids=set(g)
        if any(len(ids.intersection(h))>=.80*len(ids) for h in keep):continue
        p=d.iloc[list(g)]
        a=arc(p)
        a.sig[:]=.145
        r=a.grid(nr=260,nv=11)
        if r is None:continue
        st,loss,rms,lo,hi=r
        if rms>.25:continue
        e=elements(st)
        if e['q']<5 or e['r']<26:continue
        ref=p.iloc[len(p)//2]
        name,sep=cat.near(ref.utc,'X05',ref.ra,ref.dec,1)[0]
        med=p.V.median()
        keep.append(ids)
        fitted.append(dict(n=len(g),days=p.utc.astype(int).nunique(),span=np.ptp(p.utc),rms=rms,lo=lo,hi=hi,
                H=med-10*np.log10(e['r']),Hmin=med-10*np.log10(hi),V=med,ra=ref.ra,dec=ref.dec,
                near=name,sep=sep,epoch=a.epoch,ids=' '.join(p.measurement_id.astype(str)),
                **e,**dict(zip(cols,st))))
    return pd.DataFrame(fitted)


def tile(i,w):
    start=time.monotonic()
    d=select(raw(i))
    d['mjd']=d.utc
    x=coord(d,centers_at(i))
    z=pd.read_csv(w/'triples.csv.gz')
    groups=set()
    for j in range(0,len(z),16000):
        groups.update(support(d,x,z.iloc[j:j+16000]))
    ordered=sorted(groups,key=lambda v:(-len(v),v))
    print('supported',i,len(z),len(ordered),'seconds',round(time.monotonic()-start,2),flush=True)
    f=solve(d,ordered) if ordered else pd.DataFrame()
    record=dict(tile=i,supported=len(ordered),qualified=len(f))
    if len(f):
        f.to_csv(w/'fits.csv',index=False)
        ids=set(' '.join(f.ids).split())
        d[d.measurement_id.astype(str).isin(ids)].to_csv(w/'sources.csv',index=False)
        print(f[['n','days','span','lo','r','hi','rms','H','near','sep']].head(8).round(3).to_string(index=False),flush=True)
        record.update(near=int(sum(f.sep<10)),promising=int(sum((f.sep>45)&(f.H<6.4))))
    print('qualified',record,'seconds',round(time.monotonic()-start,2),flush=True)
    (w/'consensus.json').write_text(json.dumps(record))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    a=p.parse_args()
    end=time.monotonic()+60*a.minutes
    done=set()
    while True:
        for i,c in enumerate(centers()):
            w=stream/f'{i:03d}'
            if i in done or (w/'consensus.json').exists() or not (w/'tested.json').exists():continue
            if (ROOT/'halt').exists() or (stream/'stop').exists():raise SystemExit
            done.add(i)
            tile(i,w)
        if time.monotonic()>=end:break
        time.sleep(35)
