"""Recover southern exposures and refit the paired predictions in tile 50."""
from sky_edgeextra import *
from orbit import Fit

def join(p,z):
    v=pd.read_csv(p/'points.csv')
    v['id']='SM'+v.object_id.astype(str)
    v['code']=site
    y=z.copy()
    y['sig']=.26
    y['id']=y.oid
    y['code']='I41'
    y['V']=y.magpsf+y.fid.map({1:-.43,2:.32,3:.55})
    k=['id','mjd','ra','dec','sig','code','V']
    return pd.concat([v[k],y[k]],ignore_index=True)

def run(d,a,h):
    out=[]
    seen=set()
    for j in rows:
        r=a.set_index('row').loc[j]
        fifth=h[(h.row==j)&(h.control==0)].iloc[0].id
        ids=sorted(r['ids'].split()+[fifth])
        if tuple(ids) in seen:continue
        seen.add(tuple(ids))
        pts=d[d.id.isin(ids)].sort_values('mjd')
        assert set(ids)==set(pts.id)
        print('try',j,ids,len(pts),'spread',round(np.ptp(pts.V.to_numpy()),3))
        for omit in ['all']+ids:
            x=pts[pts.id!=omit]
            y=pts[pts.id==omit]
            f=Fit(x.mjd,x.code.to_numpy(),x.ra,x.dec,np.hypot(x.sig,.1),epoch=r.epoch,
                  limits=(pts.mjd.min()-10,pts.mjd.max()+1)).solve(r[statecols].to_numpy(float))
            g=elements(f.state)
            b=dict(row=j,omit=omit,n=len(x),rms=f.rms,maxerr=max(norm(f.res)),chi=f.chi2,
                   q=g['q'],r=g['r'],e=g['e'],i=g['inc'],H=pts.V.median()-10*np.log10(g['r']))
            if len(y):
                u,cov,_=f.predict(y.mjd,y.code.to_numpy())
                sep=AS*norm(vec(*u.T)-vec(y.ra,y.dec))
                b['worst']=max(sep)
                b['formal']=np.sqrt(np.max(np.linalg.eigvalsh(cov)))
            out.append(b)
    q=pd.DataFrame(out)
    print(q.round(4).to_string(index=False))
    return q
def local():
    w=folder/'50'
    z=pd.read_csv(folder/'associations.csv.gz')
    x=join(w,z)
    a=pd.read_csv(w/'gravity.csv')
    h=pd.read_csv(w/'hits.csv')
    run(x,a,h).to_csv(w/'omission.csv',index=False)
if __name__=='__main__':local()
