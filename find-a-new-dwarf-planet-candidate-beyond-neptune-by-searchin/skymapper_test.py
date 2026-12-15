"""Measure within-night SkyMapper selection against catalog predictions."""
import argparse
from skymapper import *
from ztf_controls import names,shifts
from sky import vec,norm,AS,unit,basis
from orbit import Fit
from known import Catalog
from proximity import state


def truth(cat,name,d):
    j=next(j for j,n in enumerate(cat.name) if n.endswith(' '+name))
    t,ix=np.unique(d.mean_epoch.to_numpy(),return_inverse=True)
    f=Fit(t,site,np.zeros(len(t)),np.zeros(len(t)),.20,epoch=cat.t[j])
    v=f.evaluate(state(cat,j),f.t,f.obs)[0]
    obs=vec(d.raj2000,d.dej2000)
    deltas=norm(v[ix]-obs)*AS
    b=basis(v)[:,:2]
    off=[]
    for p in shifts:
        u=unit(v+np.einsum('i,nij->nj',p,b)/AS)
        off.append(int(sum(norm(u[ix]-obs)*AS<1.5)))
    return deltas,off


def run(c,i):
    t=get(groups(*controls[i][:2],2.))
    d=t[t.ngood>0].copy()
    e,o=truth(c,names[i],d)
    d['sep']=e
    d['fixed']=d[['gaia_dr3_dist1','ps1_dr1_dist','ls_dr9_dist','nsc_dr2_dist']].min(axis=1)
    d['V']=np.nanmedian(d[['g_psf','r_psf','i_psf','z_psf']].values+np.array([-.43,.30,.54,.68]),axis=1)
    print('input',i,len(t),len(d),'loose',sum((d.fixed.fillna(99)>1.15)&d.V.notna()),
          'matches',sum(e<1.5),'controls',o,flush=True)
    print(d.nsmallest(10,'sep')[['object_id','mean_epoch','rms_epoch','ngood','flags','class_star','V','fixed','sep']].round(4).to_string(index=False))
    d[d.sep<1.5].to_csv(root/(names[i]+'.csv'),index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ids',nargs='+',type=int)
    a=p.parse_args()
    c=Catalog()
    for j,i in enumerate(a.ids):
        if j:time.sleep(40)
        run(c,i)
