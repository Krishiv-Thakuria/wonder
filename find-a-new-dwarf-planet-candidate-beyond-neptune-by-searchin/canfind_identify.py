"""Test possible precoveries of short published orbits using the complete MPC observations."""
from canfind_validate import *
from rubin_within_prior import original
from sky import elements
def make(name,k,c,m,work):
    w=work/str(k)
    w.mkdir(exist_ok=True,parents=True)
    if not (w/'arc.csv').exists():
        old=original(name)
        old.to_csv(w/'arc.csv',index=False)
    j=np.flatnonzero(c.name==name).item()
    pd.DataFrame([dict(body=name,id=k,epoch=c.t[j],**dict(zip(statecols,state(c,j))))]).to_csv(w/'state.csv',index=False)
    x=m[m.track==k].copy()
    x['code']='W84'
    x.to_csv(w/'new.csv',index=False)
    return w
def compare(w):
    t=pd.read_csv(w/'state.csv').iloc[0]
    b=pd.read_csv(w/'arc.csv',dtype={'code':str}).assign(sig=.16)
    x=pd.read_csv(w/'new.csv',dtype={'code':str})
    if not len(x):return
    ref=t[statecols].to_numpy(float)
    lim=(min(x.mjd.min(),b.mjd.min())-4,max(x.mjd.max(),b.mjd.max())+4)
    def fit(d,s):
        return Fit(d.mjd,d.code,d.ra,d.dec,d.sig,epoch=t.epoch,limits=lim).solve(s)
    old=fit(b,ref)
    def predict_at(f,x):
        p,v,_=f.predict(x.mjd.to_numpy(),x.code.to_numpy())
        return AS*norm(vec(*p.T)-vec(x.ra,x.dec)),np.sqrt(np.linalg.eigvalsh(v)[:,1])
    err,sig=predict_at(old,x)
    code=b[b.code=='W84']
    extra=np.array([not any(abs(code.mjd-a)<3./86400) for a in x.mjd])
    x['extra']=extra
    x['pre']=err
    x['sigma']=sig
    joint=pd.concat([b,x[extra]],ignore_index=True)
    f=fit(joint,ref)
    x['post']=predict_at(f,x)[0]
    print(t.body,t.id,'published',len(b),'nights',b.mjd.astype(int).nunique(),'new',sum(extra),
          'span',np.round([np.ptp(b.mjd.to_numpy()),np.ptp(joint.mjd.to_numpy())],2),
          'RMS',np.round([old.rms,f.rms],4),'before/sigma/worst',np.round([max(err),max(sig),max(x.post)],3),'dchi',round(f.chi2-old.chi2,3),flush=True)
    print(x[['expnum','mjd','V','sig','extra','pre','sigma','post']].round(4).to_string(index=False),flush=True)
    return old,f,x
def live():
    c=Catalog()
    w=folder/'identify'
    m=pd.read_csv(folder/'points.csv.gz')
    q=pd.read_csv(folder/'nominal.csv')
    for k in [216417,21783,365680,403831,55600,133712,176916,425859,236704]:
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        name=q.set_index('id').loc[k].body
        dest=w/str(k)
        fresh=not (dest/'arc.csv').exists()
        print(k,name,flush=True)
        try:compare(make(name,k,c,m,w))
        except Exception as e:
            print(type(e).__name__,str(e)[:120],flush=True)
            if getattr(getattr(e,'response',None),'status_code',None) in (403,429):return
        if fresh:time.sleep(42)
if __name__=='__main__':live()
