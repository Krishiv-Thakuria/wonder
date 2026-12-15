"""Read all NSC objects near the long prediction, then query individual measurements by ID."""
from decam_bulge14 import *
from skymapper import cone,get
from decam_colorid import measure
def cones():
    a=plan()
    f=solution('long')
    for day in days:
        x=a[a.night==day]
        rd,c,_=f.predict(x.mid.to_numpy(),'W84')
        ra,dec=rd.mean(axis=0)
        width=max(AS*norm(vec(*rd.T)-vec(ra,dec)))
        yield day,ra,dec,width+7,x
def search():
    w=path/'ids'
    w.mkdir(exist_ok=True)
    p=w/'sources.csv'
    if not p.exists():
        terms=[cone(ra,dec,r/3600,'ra','dec') for day,ra,dec,r,x in cones()]
        sql=('SELECT id,ra,dec,ndet,deltamjd,mjd,flags,rmag,imag,zmag FROM ext.nsc_dr2 WHERE ('+' OR '.join(terms)+')')
        a=get(sql)
        a.to_csv(p,index=False)
    a=pd.read_csv(p)
    print('objects',len(a),'measurements',a.ndet.sum(),flush=True)
    g=solution('long')
    indices=[]
    for day,ra,dec,r,x in cones():
        rd,c,_=g.predict(x.mid.to_numpy(),'W84')
        v=vec(*rd.T)
        dist=AS*norm(vec(a.ra,a.dec)[:,None,:]-v)
        gap=np.min(dist,axis=1)
        valid=(abs(a.mjd-day)<a.deltamjd+1.)&(gap<4.)
        indices.extend(a.index[valid])
        print(day,int(sum(valid)),'nearest',np.round(np.sort(gap[valid])[:6],3),flush=True)
    d=a.loc[sorted(set(indices))]
    print('likely',len(d),sum(d.ndet),flush=True)
    if sum(d.ndet)>38000 or len(d)>152:raise ValueError('split')
    q=measure(d,w)
    if q is not None:
        for day,ra,dec,r,x in cones():
            review(g,w/'measure.csv.gz',x)
if __name__=='__main__':search()
