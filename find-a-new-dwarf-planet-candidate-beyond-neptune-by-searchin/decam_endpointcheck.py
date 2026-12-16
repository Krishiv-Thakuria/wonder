"""Fit additional positions individually, then require support in another exposure."""
from decam_endpoint import *
from decam_fragmentextend import distances
from scipy.spatial import cKDTree
def fit(p,ex):
    a=pd.read_csv(p/'broad'/'measure.csv.gz')
    m=timed(a[a.exposure.isin(ex.exposure)],ex)
    x=pd.read_csv(p/'motion.csv')
    print('base',len(x),'additional',len(m),'exposures',m.expnum.nunique(),'nights',(m.mjd-.6).astype(int).nunique(),flush=True)
    rows=[]
    for name,z in m.groupby('objectid'):
        if (ROOT/'halt').exists():return
        q=pd.concat([x,z]).sort_values('mjd').reset_index(drop=True)
        if not q.expnum.is_unique:continue
        r=profile(q,nr=520,nv=27)
        if not len(r):continue
        s=r[r.delta<9]
        y=m[~m.expnum.isin(z.expnum)]
        ds=distances(s,y)
        b=r.iloc[0]
        h=ds.min(axis=0)
        j=h.argmin()
        k=y.iloc[j]
        rows.append(dict(id=name,n=len(z),exp=z.expnum.iloc[0],night=int(z.mjd.mean()-.6),V=z.V.median(),dV=abs(z.V.median()-x.V.median()),
            rms=b.rms,chi=b.chi,err=b['max'],H=b.H,hmin=s.H.min(),hmax=s.H.max(),d=b.r,extra=k.objectid,dist=h[j],
            dt=abs(k.mjd-z.mjd.mean())*24,ratio=(z.fwhm/ex.set_index('exposure').loc[z.exposure,'fwhm'].to_numpy()).median()))
    if not rows:return
    t=pd.DataFrame(rows)
    t.to_csv(p/'broad'/'options.csv',index=False)
    print('with bound samples',len(t),'chi<22',sum(t.chi<22),'another exposure within 1',sum(t.dist<1.))
    for q in [t[t.n>1],t.nsmallest(6,'dist'),t.nsmallest(5,'chi')]:
        print(q.round(3).to_string(index=False))
    return t
if __name__=='__main__':fit(area/'4'/'106231_13010',all_visits())
