"""Anisotropic outside-cone predictions and shifted trials."""
import argparse,json
import numpy as np,pandas as pd
from ztf_outside import dest,search,Fit,site,cols
from sky import vec,AS,basis,norm,elements

saved=dest/'001'/'outside'
shifts=np.array([0.,-60.,-45.,-30.,-15.,15.,30.,45.,60.])


def evaluate(r,x,point):
    x=x.sort_values('mjd')
    u=float(point.mjd)
    f=Fit(x.mjd.values,site,x.ra.values,x.dec.values,.20,epoch=r.epoch,
          limits=(min(x.mjd.min(),u)-1,max(x.mjd.max(),u)+1)).solve(r[cols].to_numpy(dtype=float))
    rd,c,_=f.predict(np.array([u]),site)
    v=vec(*rd[0])
    p=vec(point.ra,point.dec)
    delta=(p-v)@basis(v)[:2].T*AS
    values,axes=np.linalg.eigh(c[0]+np.eye(2)*.20**2)
    sig=np.sqrt(values)
    perp,along=delta@axes
    raw=np.hypot((perp-shifts)/sig[0],along/sig[1])
    e=elements(f.state)
    return dict(distance=norm(p-v)*AS,minor=sig[0],major=sig[1],perp=perp,along=along,
                deviation=raw[0],rms=f.rms,r=e['r'],q=e['q'],a=e['a'],
                best=shifts[np.argmin(raw)],closest=raw.min(),**dict(zip(cols,f.state)))


def run(i=1):
    w=dest/f'{i:03d}'/'outside'
    a,b,d,h,s=search(i,radius=210.)
    if not len(h):return
    # Include up to 90 arcseconds in either principal direction, eight
    # controls extending to 60 arcseconds and a generous outer margin.
    rows=[]
    for j,y in enumerate(h.itertuples()):
        r=a.iloc[y.trial]
        x=b.iloc[r[['i','j','k','l']].values.astype(int)]
        p=d.iloc[y.member]
        if p.id!=y.id:raise ValueError('index mismatch')
        try:
            rec=evaluate(r,x,p)
            rows.append(dict(trial=y.trial,other=y.id,ids=r.ids,epoch=r.epoch,**rec))
        except (ValueError,np.linalg.LinAlgError,OverflowError):continue
        if j%100==0:print('gravitational fit',j,'of',len(h),flush=True)
    q=pd.DataFrame(rows)
    passed=(q.a>0)&(q.q>8)&(q.rms<.34)&(q.minor<2.)&(q.major<40.)&(q.closest<3.)
    m=q[passed].copy()
    print('sample',len(q),'pass',len(m),'by control',m.groupby('best').size().reindex(shifts,fill_value=0).to_list())
    print(m.sort_values('closest')[['trial','other','distance','minor','major','closest','best','rms','r']].round(5).to_string(index=False))
    print('nearest nominal cases',q.nsmallest(3,'deviation')[['trial','other','distance','minor','major','deviation','rms','q']].round(5).to_string(index=False))
    q.to_csv(w/'all.csv',index=False)
    m.to_csv(w/'qualified.csv',index=False)
    pts=set(' '.join(q.ids).split())
    b[b.id.isin(pts)].to_csv(w/'inside.csv',index=False)
    d[d.id.isin(q.other)].to_csv(w/'targets.csv',index=False)
    (w/'wide.json').write_text(json.dumps(dict(seeds=len(a),tests=len(d),counts=s.tolist(),checked=len(q),passed=len(m))))


if __name__=='__main__':run()
