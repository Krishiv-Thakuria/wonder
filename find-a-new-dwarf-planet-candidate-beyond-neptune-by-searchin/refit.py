"""Fit each promising triplet to its native rows and predict every extra night."""
import numpy as np
import pandas as pd
from sky import DATA,AS,rows,norm,basis,vec,tdb,observer,elements,stations
from fourth import load_seeds
from tracks import load,group_rows
from orbit import Fit

def makefit(a,epoch,state):
    sigma=np.where(np.isin(a['code'],[b'X05',b'F52',b'W84',b'F51',b'T09',b'568']),.16,.28)
    return Fit(a['mjd'],a['code'],a['ra'],a['dec'],sigma,epoch=epoch,limits=(47500,62000)).solve(state)

def check(tag="triples",max_sep=5):
    seeds,s=load_seeds(tag)
    extra=pd.read_csv(DATA/tag/'extra.csv')
    frames,ids=load()
    out=[]
    for seed,g in extra.groupby('seed'):
        if g.sep.min()>max_sep: continue
        x=seeds.loc[seed]
        idx=x[['i','j','k']].astype(int).to_numpy()
        raw=group_rows(frames,ids,s.orig.values[idx])
        st=x[['x','y','z','vx','vy','vz']].to_numpy(dtype=float)
        f=makefit(raw,x.epoch,st)
        other=rows()[g.row.to_numpy()]
        if any(o not in stations() for o in other['code']):continue
        p,cov,r=f.predict(other['mjd'],other['code'])
        v=vec(*p.T)
        err=AS*np.einsum('ijk,ik->ij',basis(v)[:,:2],vec(other['ra'],other['dec'])-v)
        ds=norm(err)
        combined=np.concatenate([raw,other])
        joint=makefit(combined,x.epoch,f.state)
        el=elements(joint.state)
        out.append(dict(seed=seed,arc=np.ptp(raw['mjd']),n=len(raw),rms=f.rms,added=len(g),
                        gap=g.gap.min(),check_min=ds.min(),check_max=ds.max(),
                        check_rms=np.sqrt(np.mean(ds**2)),max_sigma=np.max(np.sqrt(np.linalg.eigvalsh(cov))),
                        joint=joint.rms,joint_max=norm(joint.res).max(),q=el['q'],a=el['a'],inc=el['inc'],r=el['r']))
        if len(out)%10==0:
            pd.DataFrame(out).to_csv(DATA/tag/'fit.partial.csv',index=False)
            print(seed,len(out),min(x['joint'] for x in out),flush=True)
    d=pd.DataFrame(out)
    d.to_csv(DATA/tag/'fit.csv',index=False)
    print('tested',len(d))
    print(d.nsmallest(10,'joint').round(4).to_string(index=False))
    print('holdout rms < 0.5 and joint rms < 0.3',len(d[(d.check_rms<.5)&(d.joint<.3)]))
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--tag',default='triples')
    p.add_argument('--max-sep',type=float,default=5.)
    opt=p.parse_args()
    check(opt.tag,opt.max_sep)
