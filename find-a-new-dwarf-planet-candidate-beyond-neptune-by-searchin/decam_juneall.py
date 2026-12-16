"""Count repeated-object contamination and extra positions across all June 2013 DECam visits."""
from decam_bulgeindex import *
from decam_bulge31 import individual,solve31
from sky import observer
def windows(ex,m):
    x=ex[ex.mjd.astype(int).isin([56454,56455])].copy()
    x['mid']=x.mjd+x.exptime/172800.
    y,_,_=m.predict(x.mid.to_numpy(),'W84')
    miss=AS*norm(vec(*y.T)-vec(x.ra,x.dec))
    x['ra0'],x['dec0']=y.T
    return x[miss<1.1*3600].sort_values('mid').reset_index(drop=True)
def cones13(x):
    # Group in chunks along motion to limit the number of unrelated IDs.
    terms=[]
    for t,y in x.groupby((x.mid*8).astype(int)):
        ra,dec=y.ra0.mean(),y.dec0.mean()
        r=max(AS*norm(vec(y.ra0,y.dec0)-vec(ra,dec)))+4.3
        terms.append(cone(ra,dec,r/3600.,'ra','dec'))
    return ('SELECT id,ra,dec,ndet,deltamjd,mjd,flags,rmag,rerr,fwhm FROM ext.nsc_dr2 WHERE ('+' OR '.join(terms)+')')
def gather():
    w=path/'june'
    w.mkdir(exist_ok=True)
    ex=all_visits()
    d,u,v=individual(ex=ex)
    m=solution('short')
    q=windows(ex,m)
    print('visits',len(q),flush=True)
    p=w/'sources.csv'
    if not p.exists():get(cones13(q)).to_csv(p,index=False)
    a=pd.read_csv(p)
    dv=AS*norm(vec(a.ra,a.dec)[:,None]-vec(q.ra0,q.dec0)[None])
    dt=abs(a.mjd.to_numpy()[:,None]-q.mjd.to_numpy()[None])
    keep=(dv<1.55)&(dt<(a.deltamjd.to_numpy()[:,None]+.00001))
    b=a[keep.any(axis=1)&~a.id.isin(d.objectid)]
    print('objects',len(a),'new',len(b),'measurements',sum(b.ndet),'seed',a.id.isin(d.objectid).sum(),flush=True)
    if len(b)>144 or sum(b.ndet)>18000:raise ValueError('split')
    if not len(b):return
    z=measure(b,w)
    if z is not None:inspect(z,q)
def inspect(z,q):
    y=z.merge(q[['expnum','mid','ra0','dec0','exposure']],on='exposure',validate='many_to_one')
    y['miss']=AS*norm(vec(y.ra,y.dec)-vec(y.ra0,y.dec0))
    b=y[y.miss<1.45].sort_values('mid').copy()
    print('new within 1.45',len(b),'under .45',sum(b.miss<.45))
    print(b.nsmallest(15,'miss')[['objectid','expnum','mid','mag_auto','magerr_auto','miss','flags']].round(4).to_string(index=False))
    return b
if __name__=='__main__':gather()
