"""Fit paired single-night motions within Rubin before searching for earlier seasons."""
from rubin_decaprior import *
from rubin_decacross import Bundle
from rubin_prior import sources
from scipy.sparse.csgraph import connected_components
from scipy.sparse import coo_matrix

w=out/'days'
def nom(d):
    a=Bundle(d,'X05')
    i,j=cKDTree(a.u).query_pairs(.134,output_type='ndarray').T
    dt=a.t[j]-a.t[i]
    use=(dt>.55)&(abs(a.V[i]-a.V[j])<1.07)&(norm(a.u[i]-a.u[j])<np.minimum(.134,dt*.00089+2.e-6))
    i,j=i[use],j[use]
    print('near',len(dt),'short',len(i),flush=True)
    dt=a.t[j]-a.t[i]
    # Minimum tangential velocity from the two directions alone.
    po=dot(a.o,a.u)
    tr=a.u[j]-a.u[i]
    projected=a.o-po[:,None]*a.u
    linear=projected[j]-projected[i]
    lo=np.full(len(i),1.e6)
    for r in np.geomspace(26.,460.,104):
        v=norm(r*tr+linear)/dt
        lo=np.minimum(lo,v*np.sqrt(r/(2*SYSTEM)))
    k=lo<1.34
    i,j=i[k],j[k]
    dt=a.t[j]-a.t[i]
    print('tangent',len(i),flush=True)
    ri,rj=a.u[i],a.u[j]
    p,q=a.o[i],a.o[j]
    oi,oj=po[i],po[j]
    c1=dot(p,p)-oi**2
    c2=dot(q,q)-oj**2
    best=np.full(len(i),1.e8)
    states=np.zeros((len(i),6))
    epoch=np.zeros(len(i))
    for r in np.geomspace(26.,462.,250):
        if stop():raise SystemExit
        s=np.sqrt(r*r-c1)-oi
        x=p+s[:,None]*ri
        for alpha in [0.,-.42,.42,-.82,.82]:
            r2=r+alpha*np.sqrt(2*SYSTEM/r)*dt
            b=np.sqrt(r2*r2-c2)-oj
            y=q+b[:,None]*rj
            lag=dt-(b-s)/C
            f=SYSTEM*lag**2/((r+r2)/2)**3
            g=lag*(1.-f/6)
            v=(y-(1.-f[:,None]*.5)*x)/g[:,None]
            v2=((1.-f[:,None]*.5)*y-x)/g[:,None]
            def err(ix,m,l):
                value=np.einsum('nij,nj->ni',a.w[ix],m-a.v[ix])/l[:,None]
                return norm(value-a.rate[ix])/a.err[ix]
            score=err(i,v,s)**2+err(j,v2,b)**2
            passed=(score<best)&(dot(v,v)*r<2*SYSTEM)
            best[passed]=score[passed]
            states[passed,:3]=x[passed]
            states[passed,3:]=v[passed]
            epoch[passed]=a.t[i[passed]]-s[passed]/C
    m=best<18.
    t=pd.DataFrame(dict(start=a.d.cluster.loc[i[m]].to_numpy(),end=a.d.cluster.loc[j[m]].to_numpy(),days=dt[m],
       V=.5*(a.V[i[m]]+a.V[j[m]]),rate=np.sqrt(best[m]),epoch=epoch[m],r=norm(states[m,:3])))
    t[statecols]=states[m]
    t['H']=t.V-10*np.log10(t.r)
    return t
def run():
    w.mkdir(exist_ok=True)
    a=pd.read_csv(out/'clusters.csv.gz')
    t=a[(a.speederr<2.5)&(a.rms<.185)&(a.other<=4)].sort_values('mjd')
    x=pd.read_csv(out/'exposures.csv.gz').set_index('key')
    _,prev=sources()
    b=nom(t)
    prior=set(prev.diaSourceId)
    inv=pd.read_csv('measurements/within-inventory.csv')
    inventory=set(inv.measurement_id)
    for label,y in [('xmm','xmm-positions.csv'),('cosmos','EW138-observed.csv')]:
        df=pd.read_csv('measurements/'+y)
        if 'measurement_id' in df:inventory.update(df.measurement_id)
    tab=t.set_index('cluster')
    def keys(k):return list(map(int,tab.at[k,'keys'].split()))
    obs=[x.loc[keys(k)+keys(l)] for k,l in zip(b.start,b.end)]
    b['prior']=[bool(set(d.measurement_id)&prior) for d in obs]
    b['earlier']=[bool(set(d.measurement_id)&inventory) for d in obs]
    b['n']=[len(d) for d in obs]
    b.to_csv(w/'trials.csv',index=False)
    print('retained',len(b),'published',sum(b.prior),'earlier',sum(b.earlier),'fresh',sum(~b.earlier&~b.prior),flush=True)
    print(b[~b.earlier&~b.prior].nsmallest(12,'H')[['start','end','n','days','rate','H','r']].round(3).to_string(index=False))
    if not len(b):return
    kk=np.unique(np.r_[b.start,b.end])
    v=pd.concat([x.loc[keys(k)].assign(cluster=k) for k in kk])
    v['mjd']=v.utc
    v.to_csv(w/'alerts.csv.gz')
    cat=Catalog()
    data=[]
    for k in kk:
        r=tab.loc[k]
        name,dist=cat.near(r.mjd,'X05',r.ra,r.dec,1)[0]
        data.append(dict(cluster=k,name=name,rough=dist))
    z=pd.DataFrame(data)
    z.to_csv(w/'prior.csv',index=False)
    print('clusters',len(kk),'near known',sum(z.rough<1),flush=True)
if __name__=='__main__':run()
