"""Predict every unused VST source in each field and its adjacent pointings."""
from vst_years import *
from ztf_extra import offsets
from pixels import unproject

def validate(key,adjacent):
    w=base/f'field{key}'
    if not (w/'years-orbits.csv').exists():return
    f=pd.read_csv(w/'years-orbits.csv')
    a=survey()
    idx=sorted(set(n for k in adjacent for n in grouping(k) if available(a.loc[n])))
    d,hashes=read_group(a,idx)
    obs=pd.read_csv(w/'years-positions.csv')
    print('field',key,'orbits',len(f),'three seasons',sum(f.seasons>=3),'positions',len(d),flush=True)
    out=[]
    fixed=[]
    for tile,q in d.groupby('tile'):
        t=q.mjd.iloc[0]
        sky=vec(q.ra,q.dec)
        o=observer(np.array([t]),site)[0]
        st=f[cols].to_numpy()
        dt=tdb(t)-f.epoch.to_numpy()
        x,y=st[:,:3],st[:,3:]
        tau=dt-norm(x-o)/C
        for _ in range(3):
            ff,g,_,_=fg(tau,x,y)
            z=ff[:,None]*x+g[:,None]*y-o
            tau=dt-norm(z)/C
        # Exact propagation follows for any sufficiently close extra detections.
        center=unit(z)
        sh=np.einsum('ni,mij->mnj',offsets,basis(center)[:,:2])/AS
        tree=cKDTree(sky)
        gap,k=tree.query(unit(center[:,None,:]+sh))
        used=obs[abs(obs.mjd-t)<.48].case
        inside=(AS*norm(center-vec(a.s_ra.iloc[tile],a.s_dec.iloc[tile]))<.73*3600)&(~f.case.isin(used))
        for j in np.flatnonzero(inside):
            for l in range(len(offsets)):
                b=q.iloc[k[j,l]]
                out.append(dict(case=f.case.iloc[j],ctrl=l,tile=tile,id=b.id,sep=gap[j,l]*AS,
                    delta=b.V-f.V.iloc[j],mag=b.mag,mjd=t,ra=b.ra,dec=b.dec,err=b.err))
        r=obs[abs(obs.mjd-t)>.48]
        dist,j=tree.query(vec(r.ra,r.dec))
        fixed.extend(dict(case=k.case,origin=k.id,other=q.id.iloc[i],sep=s*AS) for k,i,s in zip(r.itertuples(),j,dist) if s*AS<.85)
    b=pd.DataFrame(out)
    b.to_csv(w/'years-other.csv.gz',index=False)
    hashes.to_csv(w/'years-files.csv',index=False)
    match=pd.DataFrame(fixed,columns=['case','origin','other','sep'])
    match.to_csv(w/'years-fixed.csv',index=False)
    print('fixed cases',match.case.nunique(),flush=True)
    for rad in (.8,2.,5.):
        u=b[(b.sep<rad)&(abs(b.delta)<1.25)]
        print(rad,u.groupby('ctrl').case.nunique().to_dict(),flush=True)
    r=b[(b.ctrl==0)&(b.sep<6.)&(abs(b.delta)<1.4)]
    if not len(r):return
    pairs=[]
    for case,y in r.groupby('case'):
        p=f[f.case==case].iloc[0]
        q=obs[obs.case==case]
        fit=Fit(q.mjd,site,q.ra,q.dec,.22,epoch=p.epoch,limits=(d.mjd.min()-4,d.mjd.max()+4)).solve(p[cols].to_numpy(float))
        xy,c,_=fit.predict(y.mjd.values,site)
        y=y.assign(miss=AS*norm(vec(*xy.T)-vec(y.ra,y.dec)),sigma=np.sqrt(np.linalg.eigvalsh(c)[:,1]))
        pairs.append(y)
    z=pd.concat(pairs,ignore_index=True)
    z.to_csv(w/'years-misses.csv',index=False)
    print(z.nsmallest(7,'miss')[['case','id','sep','delta','miss','sigma']].round(3).to_string(index=False),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',type=int)
    p.add_argument('--minutes',type=float,default=0.)
    args=p.parse_args()
    end=time.monotonic()+60*args.minutes
    seen=set()
    while True:
        for i in args.fields:
            if (ROOT/'halt').exists() or (base/'stop').exists():raise SystemExit
            if i in seen or not (base/f'field{i}'/'years.json').exists():continue
            seen.add(i)
            validate(i,args.fields)
        if time.monotonic()>=end or len(seen)==len(args.fields):break
        time.sleep(60)
