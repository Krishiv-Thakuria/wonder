"""Gravitational and catalog tests of the independent four-night paths."""
import numpy as np, pandas as pd
import argparse, time
from sky import AS,C,SYSTEM,observer,tdb,vec,unit,norm,basis,elements
from orbit import Fit
from known import Catalog
from survey_download import ROOT, fields
from survey_expected import exact


def start(d,q,center):
    sel=d.iloc[[0,-1]]
    b=basis(vec(*center))
    x=observer(sel.mjd.values,'W84')@b.T
    t=tdb(sel.mjd.values)
    u=vec(sel.ra,sel.dec)@b.T
    Z=(1+q.w*(t-t[0]))/q.g
    rho=(Z-x[:,2])/u[:,2]
    r=(x+rho[:,None]*u)@b
    dt=np.diff(t-rho/C)[0]
    speed=(r[1]-r[0])/dt+.5*dt*SYSTEM*r[0]/norm(r[0])**3
    return np.r_[r[0],speed], t[0]-rho[0]/C


def fit(d,s,epoch):
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.20,epoch=epoch)
    return f.solve(s)


def evaluate(cat,d,q,center):
    s,t=start(d,q,center)
    f=fit(d,s,t)
    u=elements(f.state)
    r=u['r']
    rad_sigma=np.sqrt(unit(f.state[:3])@f.cov[:3,:3]@unit(f.state[:3]))
    j=len(d)//2
    coarse=cat.approx(f.t[j],f.obs[j])
    dist=AS*norm(coarse-f.v[j])
    idx=dist.argmin()
    near=cat.name[idx]
    xy,rho=exact(cat,idx,d.mjd.values)
    sep=AS*norm(vec(*xy.T)-f.v)
    H=np.median(d.V.values-5*np.log10(r*norm(f.state[:3]-f.obs)))
    return f,dict(mag=np.median(d.V),H=H,diam12=1329*10**(-.2*H)/np.sqrt(.12),
             r=r,dr=rad_sigma,a=u['a'],e=u['e'],q=u['q'],inc=u['inc'],
             rms=f.rms,maximum=norm(f.res).max(),near=near,catsep=dist[idx],
             catalog_rms=np.sqrt(np.mean(sep**2)),catalog_max=sep.max())


def refine(tile,center,cat,sub):
    root=ROOT/sub
    seeds=pd.read_csv(root/f'{tile:04d}.csv.gz')
    dest=ROOT/(sub+'-fits')
    dest.mkdir(exist_ok=True)
    output=[]
    if len(seeds):
        valid=pd.read_csv(root/f'{tile:04d}.sources.csv.bz2')
        for i,q in seeds.iterrows():
            ids=q[['i','j','k','l']].to_numpy().astype(int)
            d=valid.iloc[ids]
            try:
                f,rec=evaluate(cat,d,q,center)
                output.append(dict(tile=tile,seed=i,span=q.span,**rec))
                print(tile,i,'distance',round(rec['r'],2),'H',round(rec['H'],2),
                  'rms',round(rec['rms'],3),'near',rec['near'],round(rec['catalog_rms'],3),flush=True)
                np.savez(dest/f'{tile:04d}-{i}.npz',state=f.state,epoch=f.epoch,
                         cov=f.cov,res=f.res,indices=ids)
            except Exception as e:print('failed',tile,i,repr(e)[:130],flush=True)
    pd.DataFrame(output).to_csv(dest/f'{tile:04d}.csv',index=False)


def watch(sub,minutes):
    cat=Catalog()
    end=time.time()+minutes*60
    while True:
        for i,field in fields():
            if (ROOT/(sub+'-fits')/f'{i:04d}.csv').exists():continue
            if (ROOT/sub/f'{i:04d}.json').exists():refine(i,field[:2],cat,sub)
        if time.time()>end or (ROOT/'halt').exists():break
        time.sleep(40)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--minutes',type=float,default=0)
    cli.add_argument('--sub',default='pairs')
    a=cli.parse_args()
    watch(a.sub,a.minutes)
