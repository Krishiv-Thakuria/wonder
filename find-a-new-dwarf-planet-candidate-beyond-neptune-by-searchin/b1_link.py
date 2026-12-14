"""Use the B1 admissible orbit family to look for a second season.

Screens with two-body propagation. A sixth point is only a seed.
Require it to predict a seventh event and refit using full gravity.
"""
import argparse
from scipy.spatial import cKDTree
import numpy as np,pandas as pd
from survey_b1 import folder,target,exposures,Fit
from sky import rows,dtype,norm,AS,vec,tdb,observer,SYSTEM,elements,basis,stations
from anchors import Arc
from season_fifth import predict,negative,pool
from b1_alerts import alerts

def mesh(d):
    raw=np.zeros(len(d),dtype=dtype)
    for k in ('ra','dec','mjd'):raw[k]=d[k]
    raw['code']=b'W84'
    a=Arc(raw)
    z=np.arange(36.,50.,.04)
    v=np.linspace(-1.,1.,101)[:,None]*np.sqrt(2*SYSTEM/z)
    s,c,r=a.profile(z,v)
    return a,s[negative(s)&(r<.21)]


def anonymous():
    x=rows()
    u=x[(x['mjd']>55197)&(x['mjd']<61400)&(abs(x['mjd']-58736)>110)&
        (x['dec']>-17)&(x['dec']<7)&((x['ra']>332)|(x['ra']<10))]
    u=u[np.isin(u['code'],list(stations()))]
    return pd.DataFrame(dict(ra=u['ra'],dec=u['dec'],mjd=u['mjd'],station=np.char.decode(u['code']),
                             id=np.char.decode(u['name']),V=u['mag'],line=u['line']))


def search(s,a,d):
    # Within each UTC day the geocentric parallax shift is small compared
    # with this deliberately loose first pass. Refine at the actual epochs.
    hits=[]
    for day,g in d.groupby(d.mjd.astype(int)):
        t=np.array([day+.5])
        v=predict(s,tdb(t)-a.epoch,observer(t,'500'))[0][:,0]
        ds,i=cKDTree(v).query(vec(g.ra,g.dec))
        years=abs(day-a.epoch)/365.25
        keep=ds*AS<100+75*years
        if not keep.any():continue
        h=g[keep].copy()
        h['grid']=i[keep]
        h['coarse']=AS*ds[keep]
        hits.append(h)
    if not hits:return pd.DataFrame()
    return pd.concat(hits,ignore_index=True)


def refine(s,t,o,v):
    # Finite-difference derivatives include orbital curvature on multi-year arcs.
    ax=basis(v)[:,:,:2,:]
    def residue(st):
        pred=predict(st,t,o)[0]
        return (AS*np.einsum('nxij,nxj->nxi',ax,pred-v)).reshape(len(st),-1)
    best=s.copy()
    rms=np.full(len(s),np.inf)
    delta=np.array([1.e-6]*3+[1.e-9]*3)
    for _ in range(7):
        b=residue(s)
        err=np.sqrt((b*b).sum(1)/t.shape[1])
        take=err<rms
        best[take]=s[take]
        rms[take]=err[take]
        mat=[]
        for k in range(6):
            step=np.zeros_like(s)
            step[:,k]=delta[k]
            step[~negative(s+step)]*=-1
            mat.append((residue(s+step)-b)/step[:,k,None])
        jac=np.stack(mat,axis=2)
        du=(np.linalg.pinv(jac,rcond=1.e-11)@b[:,:,None])[:,:,0]
        for _ in range(20):
            bad=~negative(s-du)
            if not bad.any():break
            du[bad]*=.5
        du[~negative(s-du)]=0
        s-=du
    return best,rms


def solution(a,s,seed):
    t=tdb(seed.mjd.values)
    p=observer(seed.mjd.values,seed.station.values)
    u=vec(seed.ra,seed.dec)
    k=np.zeros(len(seed),int)
    dt=np.column_stack([a.t[None,:]+k[:,None],t])-a.epoch
    o=np.concatenate([np.broadcast_to(a.o,(len(k),*a.o.shape)),p[:,None]],axis=1)
    v=np.concatenate([np.broadcast_to(a.xyz,(len(k),*a.xyz.shape)),u[:,None]],axis=1)
    st=s[seed.grid.values].copy()
    return refine(st,dt,o,v)


def support(d,a,s,p):
    # Search all the other detections inside the same liberal corridor.
    t=tdb(p.mjd.values)
    o=observer(p.mjd.values,p.station.values)
    v=vec(p.ra,p.dec)
    t0=d.mjd.values
    for first in range(0,len(s),64):
        st=s[first:first+64]
        pred=predict(st,t[None,:]-a.epoch,o[None])[0]
        sep=AS*norm(v-pred)
        for i,j in zip(*np.where(sep<3.)):
            k=first+i
            if abs(t0[k]-p.mjd.iloc[j])<.0125:continue
            yield k,j,sep[i,j]


def check(d,f,seed,p,n,tag):
    w=pd.concat([seed.iloc[[n[0]]],p.iloc[[n[1]]]])
    x=pd.concat([d.assign(station='W84'),w],ignore_index=True)
    m=Fit(x.mjd.values,x.station.values,x.ra.values,x.dec.values,.2,epoch=f.epoch)
    g=m.solve(np.array([seed.loc[n[0],col] for col in ('x','y','z','vx','vy','vz')]))
    el=elements(g.state)
    if g.rms>.28 or el['a']<=0:return
    print(tag,w.id.astype(str).tolist(),'r',round(el['r'],3),'rms',round(g.rms,3),'peri',round(el['q'],3),
          'initial miss',round(n[2],3),'mags',w.V.values.round(2),flush=True)
    return dict(first=n[0],second=n[1],id1=str(w.id.iloc[0]),id2=str(w.id.iloc[1]),
        rms=g.rms,miss=n[2],maximum=max(norm(g.res)),**el)


def run(kind):
    folder.mkdir(exist_ok=True,parents=True)
    d,f=target()
    a,s=mesh(d)
    if kind=='alerts':raw=alerts()
    elif kind=='nsc':
        x=pool(19,exposures().sort_values('mjd').reset_index(drop=True))
        raw=x[abs(x.mjd-58736)>110].assign(station='W84')
    else:raw=anonymous()
    if not len(raw):return
    print(kind,'raw',len(raw),'states',len(s),'days',raw.mjd.astype(int).nunique(),flush=True)
    p=search(s,a,raw)
    print(kind,'corridor',len(p),flush=True)
    if not len(p):return
    p.to_csv(folder/(kind+'-corridor.csv'),index=False)
    seed=p[p.V.between(22.1,25.2)|p.V.isna()].reset_index(drop=True).copy()
    if not len(seed):return
    st,loss=solution(a,s,seed)
    seed['error']=loss
    cols=['x','y','z','vx','vy','vz']
    seed[cols]=st
    seed=seed[loss<.24].reset_index(drop=True)
    print(kind,'six-position fits',len(seed),flush=True)
    seed.to_csv(folder/(kind+'-seeds.csv'),index=False)
    out=[]
    trials=0
    for pair in support(seed,a,seed[cols].values,p):
        trials+=1
        try:
            r=check(d,f,seed,p,pair,kind)
            if r is not None:out.append(r)
        except Exception as err:print('rejected',str(err)[:65],flush=True)
    print(kind,'seventh points',trials,'passing',len(out),flush=True)
    pd.DataFrame(out).to_csv(folder/(kind+'-links.csv'),index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('kind',choices=['itf','nsc','alerts'],nargs='+')
    for kind in p.parse_args().kind:run(kind)
