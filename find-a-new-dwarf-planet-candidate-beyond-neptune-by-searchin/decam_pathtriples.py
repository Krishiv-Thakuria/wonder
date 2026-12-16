"""Test every three-node combination sharing a pair link, including incomplete triangles."""
from decam_angulargraph import *
from itertools import combinations
from scipy.stats import chi2
def walks(a):
    adj={}
    for r in a.itertuples():
        for x,y in [(r.first,r.second),(r.second,r.first)]:
            adj.setdefault(x,set()).add(y)
    triples=set()
    for x,v in adj.items():
        for a,b in combinations(v,2):triples.add(tuple(sorted([x,a,b])))
    return sorted(triples)
def check(w,ex):
    a=pd.read_csv(w/'checks.csv')
    triples=walks(a[a.known.notna()])
    if not triples:return
    z=points(w,ex)
    group={s:v for s,v in z.groupby('objectid')}
    known={}
    if (w/'identified.csv').exists():
        h=pd.read_csv(w/'identified.csv')
        known=h[h.worst<1.5].set_index('id').name.to_dict()
    rows=[]
    for keys in triples:
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        if any(k not in group for k in keys):continue
        d=pd.concat([group[k] for k in keys]).sort_values('mjd')
        if not d.expnum.is_unique or (d.mjd-.6).astype(int).nunique()<3:continue
        fixed=sum(s in known for s in keys)
        if fixed>=2:continue
        times=np.ptp(d.mjd.to_numpy())
        cols=dict(ids=' '.join(keys),matched=fixed,n=len(d),span=times,V=d.V.median(),dV=np.ptp(d.V.to_numpy()),
           clean=(d['flags']==0).mean(),shape=(d.fwhm/ex.set_index('exposure').fwhm.loc[d.exposure].to_numpy()).between(.5,1.7).mean())
        q=profile(d,nr=245,nv=9)
        if not len(q):
            rows.append(dict(**cols,chi=np.inf))
            continue
        if q.rms.iat[0]<.8+.00085*times**2:q=profile(d,nr=1200,nv=35)
        r=q.iloc[0]
        t=q[q.delta<9.]
        rows.append(dict(**cols,rms=r.rms,chi=r.chi,p=chi2.sf(r.chi,max(1,2*len(d)-6)),maxerr=r['max'],r=r.r,H=r.H,
            lo=t.r.min(),hi=t.r.max(),hmin=t.H.min(),hmax=t.H.max()))
    if rows:
        d=pd.DataFrame(rows)
        d.to_csv(w/'walks.csv',index=False)
        if 'p' not in d:return
        u=d[(d.p>.001)&(d.hmin<6.55)]
        print(w.name,len(triples),len(d),'possible',len(u),flush=True)
        if len(u):print(u[['ids','matched','n','span','V','dV','shape','rms','r','hmin','hmax']].round(4).head(7).to_string(index=False),flush=True)
def live():
    ex=all_visits()
    for f in sorted(work.glob('1???/checks.csv'),reverse=True):
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        w=f.parent
        if not (w/'walks.csv').exists():check(w,ex)
if __name__=='__main__':live()
