"""Parallax search without requiring three detections within the first 160 days."""
from vst_blind import *
import pivot
from triples import fg
from ztf_sparse import seasons

def extra(a,d):
    # Two-body screening with updated light time, followed by full orbit fits.
    links={}
    s=a[['i','j','k']].to_numpy(int)
    st=a[cols].to_numpy(float)
    v=vec(d.ra,d.dec)
    t=d.mjd.to_numpy()
    m=d.V.to_numpy()
    for dt,ix in d.groupby('mjd').indices.items():
        j=np.flatnonzero(np.min(abs(t[s]-dt),axis=1)>.48)
        if not len(j):continue
        x,w=st[j,:3],st[j,3:]
        o=observer(np.array([dt]),site)[0]
        delta=tdb(dt)-a.epoch.to_numpy()[j]
        tau=delta-norm(x-o)/C
        for _ in range(2):
            f,g,_,_=fg(tau,x,w)
            z=x*f[:,None]+w*g[:,None]-o
            tau=delta-norm(z)/C
        gap,k=cKDTree(v[ix]).query(unit(z))
        for h in np.flatnonzero(gap*AS<4.):
            ids=tuple(sorted([*s[j[h]],ix[k[h]]]))
            if np.ptp(m[list(ids)])>1.65:continue
            sep=gap[h]*AS
            if ids not in links or sep<links[ids][0]:
                links[ids]=(sep,ix[k[h]],j[h])
    return links

def run(k,fn,cap):
    w=base/f'field{k}'
    d=pd.read_csv(w/'chosen.csv.gz')
    if len(d)>cap:
        p=d.V+5*d.err+.13*abs(d['shape'])+1.6*d.ell
        d=d.loc[p.nsmallest(cap).index].sort_index().reset_index(drop=True)
    x=d.assign(code=site,mag=d.V,hours=.03,err=3.,vx=0.,vy=0.,rmin=27.,rmax=408.)
    l=pivot.Pivot(x,maglim=6.3,gate=3.)
    l.fn=fn
    l.buffer=np.empty(120000,dtype='i8')
    l.trials=0
    records=[]
    links={}
    triples=0
    def flush():
        nonlocal triples
        if not records:return
        a=pd.DataFrame(records)
        for ix,(sep,extra_id,h) in extra(a,d).items():
            if ix not in links or sep<links[ix][0]:
                links[ix]=(sep,extra_id,a.iloc[h].copy())
        triples+=len(records)
        records.clear()
    print('start',k,len(d),'nights',d.mjd.astype(int).nunique(),flush=True)
    for j in range(len(x)):
        if j%250==0:
            if (ROOT/'halt').exists() or (base/'stop').exists():raise SystemExit
            print(j,l.trials,triples+len(records),len(links),flush=True)
        ids=l.pairs(j,.48)
        left,right=ids[ids<j],ids[ids>j]
        if k!=0:
            # Only rediscover the within-season case on the control field.
            distant=l.t[j]-l.t[left]>80
            records.extend(l.screen(j,left[distant],right))
            records.extend(l.screen(j,left[~distant],right[l.t[right]-l.t[j]>80]))
        else:records.extend(l.screen(j,left,right))
        if len(records)>=30000:flush()
    flush()
    print('links',k,l.trials,triples,len(links),flush=True)
    results=[]
    packets=[]
    for j,(ix,(sep,e,h)) in enumerate(links.items()):
        q=d.iloc[list(ix)]
        if (ROOT/'halt').exists() or (base/'stop').exists():raise SystemExit
        seed=h
        try:
            y=Fit(q.mjd,site,q.ra,q.dec,.22,epoch=seed.epoch).solve(seed[cols].to_numpy(float))
        except (ValueError,np.linalg.LinAlgError):continue
        z=elements(y.state)
        if y.rms>.29 or z['a']<=0 or z['q']<9. or z['r']<28.:continue
        v=q.V.median()
        ns=len(np.unique(seasons(q.mjd.values,q.ra.iloc[0])))
        results.append(dict(case=j,ids=' '.join(q.id),rms=y.rms,span=np.ptp(q.mjd),epoch=y.epoch,
                extra=d.id.iloc[e],sep=sep,seasons=ns,H=v-10*np.log10(z['r']),V=v,spread=np.ptp(q.V),
                **z,**dict(zip(cols,y.state))))
        packets.append(q.assign(case=j))
    if results:
        s=pd.DataFrame(results)
        print(s[['case','sep','rms','span','seasons','r','q','H','spread']].sort_values('rms').head(6).round(3).to_string(index=False),flush=True)
        s.to_csv(w/'years-orbits.csv',index=False)
        pd.concat(packets,ignore_index=True).to_csv(w/'years-positions.csv',index=False)
    info=dict(field=k,selected=len(d),trials=l.trials,triples=triples,extra=len(links),accepted=len(results))
    (w/'years.json').write_text(json.dumps(info))
    print('done',info,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',type=int,nargs='+')
    p.add_argument('--cap',type=int,default=5400)
    p.add_argument('--minutes',type=float,default=0)
    args=p.parse_args()
    end=time.monotonic()+args.minutes*60
    fn=pivot.library()
    queue=set(args.fields)
    while queue:
        for k in args.fields:
            if (ROOT/'halt').exists() or (base/'stop').exists():raise SystemExit
            w=base/f'field{k}'
            if k not in queue or not (w/'done.json').exists():continue
            queue.remove(k)
            if not (w/'years.json').exists():run(k,fn,args.cap)
        if not queue or time.monotonic()>end:break
        time.sleep(45)
