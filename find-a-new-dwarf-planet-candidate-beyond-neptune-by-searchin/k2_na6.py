"""Use 2026 NA6 as a specific prior-identification hypothesis, with image tests."""
from k2_trackprior import *
from k2_ground import metadata
from k2_previous import sequence
import hashlib
alias=lead/'na6'
def observations(save=False):
    if save:
        alias.mkdir(exist_ok=True)
        a=archive('2026 NA6')
        assert len(a)==6
        b=pd.DataFrame({k:a[k] for k in ['mjd','ra','dec','mag']})
        for k in ['code','band']:b[k]=np.char.decode(a[k])
        b.to_csv(alias/'x05.csv',index=False)
        print('MPC source hash',hashlib.sha256((DATA/'2026_NA6.obs80').read_bytes()).hexdigest())
    return pd.read_csv(alias/'x05.csv')
def solution(err=.1):
    a=observations()
    return joint(tdb(a.mjd.to_numpy()),observer(a.mjd.to_numpy(),a.code.to_numpy(str)),
                 vec(a.ra.to_numpy(),a.dec.to_numpy()),846,err,True)
def sky(fit,t,o):
    u,du,rho=fit.evaluate(fit.state,t,o)
    m=np.einsum('nij,njk->nik',basis(u)[:,:2],du)*AS
    cov=m@fit.cov@m.swapaxes(1,2)
    sig=np.sqrt(np.maximum(0.,np.linalg.eigvalsh(cov)))
    ra,dec=lonlat(u)
    return pd.DataFrame(dict(tdb=t,ra=ra,dec=dec,rho=rho,smin=sig[:,0],smax=sig[:,1],
             xx=cov[:,0,0],xy=cov[:,0,1],yy=cov[:,1,1]))
def model(fit):
    return pd.DataFrame([dict(zip(cols,fit.state),epoch=fit.epoch)])
def audit(fit,labels):
    a=read_maps(labels)
    m=directions(a,model(fit))
    s,n,v,w=fixed(a,m)
    print(labels,'fit score',s[0],n[0],'positive',sum((v[:,0]>0)&(w[:,0]>.01)),flush=True)
    return s[0]
def freeze():
    observations(True)
    results=[]
    for err in [.6,.2,.1,.05,.03]:
        fit=solution(err)
        state=fit.state
        z=elements(state)
        print('X05 err',err,'chi2',fit.chi2,'r',norm(state[:3]),{k:round(float(v),4) for k,v in z.items()})
        print(fit.res.round(3))
        results.append(dict(err=err,**model(fit).iloc[0].to_dict(),**z,chi2=fit.chi2,
              space_max=norm(fit.res[:2]).max(),ground_max=norm(fit.res[2:]).max()))
        if err==.1:
            for lab in ['A','B','C','ABC']:audit(fit,lab)
    pd.DataFrame(results).to_csv(alias/'solutions.csv',index=False)
    fit=solution()
    ts=np.arange(57500.,57572.,.02)
    k=sky(fit,ts,spline()(ts))
    print(k.iloc[::500].round(4).to_string(index=False))
    k.to_csv(alias/'kepler.csv.gz',index=False)
    dates=metadata().sort_values('mid')
    t=dates.mid.to_numpy()
    p=sky(fit,tdb(t),observer(t,'W84'))
    p['expnum']=dates.EXPNUM.to_numpy();p['utc']=t
    p.to_csv(alias/'decam.csv',index=False)
    print(p[p.expnum.isin([547328,547331,547513,548619])].round(6).to_string(index=False))
    pd.DataFrame(dict(index=sequence(),group=np.repeat(['G','H'],21))).to_csv(alias/'previous.csv',index=False)
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    else:
        fit=solution()
        fit.report()
        for label in sys.argv[1:]:audit(fit,label)
