"""Export RL00js0 inputs and orbital covariance, score entire held seasons."""
import json
import numpy as np,pandas as pd
from sky import DATA,AS,vec,basis,norm,elements
from alerts import alerts
from prediction import observations,fit

def run():
    data=observations()
    shared=.08
    f=fit(data,shared)
    ids=pd.read_csv(DATA/'measured.csv').exp.astype(str).tolist()
    data['source']=(['CFHT '+x for x in ids]+['DECam 857769 S18','CFHT 2880160+2880169+2880173']
                    +['MPC ITF RL00js0']*(len(data)-8)+['Fink CRVAL '+k for k in alerts])
    data['shared_sigma']=shared
    control=np.load(DATA/'updated.npz')
    np.testing.assert_allclose(f.state,control['state'],rtol=1e-9,atol=1e-11)
    np.testing.assert_allclose(f.cov,control['cov'],rtol=1e-7,atol=1e-18)
    solution=dict(label='RL00js0',epoch_mjd_tdb=f.epoch,frame='barycentric ICRF',
        units=['au']*3+['au/day']*3,order=['x','y','z','vx','vy','vz'],
        state=f.state.tolist(),covariance=f.cov.tolist(),chi2=f.chi2,
        rms_arcsec=f.rms,shared_sigma_arcsec=shared,grouping='UTC year',
        ecliptic_elements_au_deg={k:float(x) for k,x in elements(f.state).items()})
    (DATA/'rl00js0-orbit.json').write_text(json.dumps(solution,indent=2,allow_nan=False)+'\n')
    data[['joint_east','joint_north']]=-f.res
    totals=[]
    for year,b in data.groupby('year'):
        h=fit(data[data.year!=year],shared)
        t=b.mjd.to_numpy()
        from sky import tdb,observer
        u,du,_=h.evaluate(h.state,tdb(t),observer(t,b.code.values))
        ax=basis(u)[:,:2]
        design=(ax@du*AS).reshape(-1,6)
        error=np.einsum('nij,nj->ni',ax,vec(b.ra.values,b.dec.values)-u)*AS
        # Holdout prediction errors share both the training orbit covariance
        # and the common frame offset of the held year. Keep all cross terms.
        cov=design@h.cov@design.T
        cov+=np.kron(np.diag(b.sigma.values**2)+shared**2,np.eye(2))
        chol=np.linalg.cholesky(cov)
        pull=np.linalg.solve(chol,error.ravel())
        chi=float(pull@pull)
        np.save(DATA/f'rl00js0-omitted-{year}.npy',cov)
        data.loc[b.index,['test_east','test_north']]=error
        data.loc[b.index,'prediction_error']=norm(error)
        totals.append(dict(year=year,n=len(b),dof=2*len(b),chi2=chi,
                   rms=np.sqrt(np.mean(norm(error)**2)),worst=max(norm(error))))
    data.to_csv(DATA/'rl00js0-positions.csv',index=False)
    stats=pd.DataFrame(totals)
    stats.to_csv(DATA/'rl00js0-omitted.csv',index=False)
    print(stats.round(5).to_string(index=False))
    assert np.isfinite(data.prediction_error).all()
    print('joint observations',len(data),'joint RMS',f.rms)
if __name__=='__main__':run()
