"""Explicit uncertainties for W84 predictions conditioned on a single extra detection."""
from decam_junedipole import *
from decam_colortest import all_visits,timed
from canfind_link import prepare
from orbit import Gravity
from sky import unit
p=folder

def inputs():
    x=pd.read_csv(p/'both.csv')
    g5=pd.read_csv(p/'g5.csv')
    a=g5.iloc[[-1]].assign(sig=.25,objectid='ITF3')
    assert min(abs(x.mjd-a.mjd.item()))>.6
    x=pd.concat([x,a],ignore_index=True)
    t=pd.read_csv(p/'extra'/'neighbors.csv')
    u=pd.read_csv(p/'extra'/'timed.csv')
    epoch=pd.read_csv(p/'constrained.csv').epoch.iat[0]
    return x,t,u,epoch

def check(f,z,times='mid',station='W84'):
    t,idx=np.unique(z[times].to_numpy(),return_inverse=True)
    uv,c,_=f.predict(t,station)
    a=vec(*uv.T)
    off=(vec(z.ra,z.dec)-a[idx])*AS
    proj=(basis(a)[idx,:2]@off[:,:,None])[:,:,0]
    cov=c[idx]+np.eye(2)*.27**2
    q=z.copy()
    q['gap']=norm(off)
    q['score']=np.sqrt(np.einsum('ni,nij,nj->n',proj,np.linalg.inv(cov),proj))
    q['major']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    return q.sort_values('score')
def solutions():
    x,t,u,epoch=inputs()
    g=Gravity(53000,62500)
    for i,r in t.iterrows():
        if r.q<14:continue
        a=pd.concat([x,u[u.objectid==r.id]],ignore_index=True)
        f=Fit(a.mjd,'W84',a.ra,a.dec,a.sig,epoch=epoch)
        f.g=g
        try:f.solve(r[statecols].to_numpy(float))
        except (ValueError,ArithmeticError,RuntimeError,np.linalg.LinAlgError):continue
        el=elements(f.state)
        if el['e']>=1 or el['q']<14:continue
        yield r,a,f
def search():
    x,t,u,epoch=inputs()
    root=p.parent
    d=pd.concat([prepare(w/'seasons',(20.,24.8)) for w in [root,root/'add']],ignore_index=True)
    d=d.drop_duplicates('id').reset_index(drop=True)
    d=d.assign(mid=np.round(d.mid*14400)/14400.)
    times=pd.read_csv(p/'all_visits.csv')
    times=times[abs(times.mid-57180)>130]
    v=vec(times.ra,times.dec)
    results=[];plans=[]
    for r,a,f in solutions():
        if (ROOT/'halt').exists():break
        el=elements(f.state)
        e=times[abs(times.mid-r.mid)>.6].copy()
        coords,cov,_=f.predict(e.mid.to_numpy(),'W84')
        e['pra'],e['pdec']=coords.T
        e['major']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
        e['sep']=AS*norm(vec(e.ra,e.dec)-vec(*coords.T))/3600.
        e['seed']=r.id
        e['c00'],e['c01'],e['c11']=cov[:,0,0],cov[:,0,1],cov[:,1,1]
        e=e[e.sep<1.14]
        plans.append(e)
        z=check(f,d[abs(d.mid-r.mid)>.6].copy())
        z['seed']=r.id
        z['q']=el['q']
        z['ref']=r.V
        z['rms']=f.rms
        results.append(z.head(60))
        h=z.iloc[0]
        print(r.id,round(el['q'],1),round(f.rms,3),round(f.chi2,1),len(e),h.id,round(h.score,3),round(h.gap,3),flush=True)
    if not results:return
    pd.concat(plans,ignore_index=True).to_csv(p/'plans.csv',index=False)
    z=pd.concat(results,ignore_index=True).sort_values('score')
    z.to_csv(p/'returns.csv',index=False)
    print(z[['seed','id','mid','ndet','ref','V','q','score','gap','major','fwhm']].round(3).head(8).to_string(index=False))
if __name__=='__main__':search()
