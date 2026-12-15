"""Fast tangent-plane uncertainty for screening widely displaced matches."""
import argparse,time
import numpy as np,pandas as pd
from sky import basis,vec,observer,tdb,AS,norm
from season_fifth import predict,negative
from ztf_extra import keys,cols,site
from ztf_ellipse import shifts,saved
from ztf_sparse import base


def uncertainties(state,epoch,date,obs,truth,floor):
    # Central finite differences include light time and the curvature
    # of the two-body orbit. Reduce steps for nearly parabolic orbits.
    dt=date-epoch[:,None]
    u=predict(state,dt,obs)[0]
    axes=basis(u)[:,:,:2]
    jac=np.empty((len(u),5,2,6))
    for j in range(6):
        dx=np.zeros_like(state)
        dx[:,j]=1.e-5 if j<3 else 5.e-9
        for it in range(10):
            bad=~(negative(state+dx)&negative(state-dx))
            if not bad.any():break
            dx[bad]*=.125
        v=predict(state+dx,dt,obs)[0]-predict(state-dx,dt,obs)[0]
        jac[:,:,:,j]=np.einsum('ntij,ntj->nti',axes,v)*(.5*AS/dx[:,j,None,None])
    design=jac[:,:4].reshape(-1,8,6)
    # The state cancels in this influence matrix. The input errors
    # are independent, isotropic and 0.20 arcsec in each coordinate.
    D=jac[:,4]@np.linalg.pinv(design,rcond=1.e-12)
    cov=(D@D.transpose(0,2,1))*.20**2+np.eye(2)*floor**2
    vals,b=np.linalg.eigh(cov)
    sig=np.sqrt(vals)
    delta=AS*np.einsum('nij,nj->ni',axes[:,4],truth-u[:,4])
    dev=np.einsum('nji,nj->ni',b,delta)
    z=np.hypot((dev[:,0,None]-shifts)/sig[:,0,None],dev[:,1,None]/sig[:,1,None])
    return pd.DataFrame(dict(minor=sig[:,0],major=sig[:,1],perp=dev[:,0],along=dev[:,1],
               deviation=z[:,0],closest=z.min(axis=1),best=shifts[z.argmin(axis=1)]))


def screen(a,b,d,h,floor=.20,station=site):
    x=np.concatenate([b.mjd.values,d.mjd.values])
    t,ix=np.unique(x,return_inverse=True)
    st=tdb(t)[ix]
    visit=observer(t,station)[ix]
    results=[]
    for j in range(0,len(h),500):
        m=h.iloc[j:j+500]
        r=a.iloc[m.trial]
        p=d.iloc[m.member]
        y=np.column_stack([r[keys].to_numpy(dtype=int),m.member.values+len(b)])
        result=uncertainties(r[cols].values,r.epoch.values,st[y],visit[y],vec(p.ra,p.dec),floor)
        results.append(result)
    return pd.concat(results,ignore_index=True)


def check():
    w=base/'001'
    a=pd.read_csv(w/'a.csv.gz')
    b=pd.read_csv(w/'d.csv.gz')
    d=pd.read_csv(saved/'outside.csv')
    h=pd.read_csv(saved/'all.csv')
    h['member']=pd.Index(d.id).get_indexer(h.other)
    assert h.member.min()>=0
    start=time.monotonic()
    pred=screen(a,b,d,h)
    pred['trial']=h.trial
    print('scored',len(h),'seconds',time.monotonic()-start)
    compare=h[(h.a>0)&(h.q>8)&(h.rms<.34)&(h.minor<2)&(h.major<40)]
    u=pred.loc[compare.index]
    print('subset',len(compare))
    for c in ['major','minor','closest']:
        print(c,'median,p95,max abs difference',np.quantile(abs(u[c]-compare[c]),[.5,.95,1.]))
    print(u.nsmallest(4,'closest').round(4).to_string(index=False))
    assert set(h[h.closest<3].trial)<=set(pred[pred.closest<6].trial)


if __name__=='__main__':check()
