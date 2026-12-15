"""Evaluate predictions of the 2025 and 2026 orbits on earlier VST pointings."""
from vst_measure import *
from rubin_twoyear import groups
from rubin_band import known
from rubin_opjoin import load,solve,cols,to_obs
from orbit import Fit
from sky import basis


def trials():
    for i,k in groups+known:
        old,d,b=load(i,k,'',False)
        start=b[cols].values.astype(float)
        p=to_obs(old)
        f=solve(p,start,b.epoch)
        first=d[d.utc.astype(int)==d.utc.astype(int).min()]
        u=solve(np.r_[p,to_obs(first)],f.state,b.epoch)
        g=solve(np.r_[p,to_obs(d)],u.state,b.epoch)
        yield b['name'],g,d.V.median()
    for i in [37,38,73]:
        name=f'band-{i}' if i==73 else f'winter-{i}'
        d=pd.read_csv(saved/f'{name}-positions.csv')
        b=pd.read_csv(saved/f'{name}-fit.csv').iloc[0]
        g=solve(to_obs(d),b[cols].values.astype(float),b.epoch)
        yield f'field{i}',g,d.V.median()


def overlaps(d,g):
    # First locate likely pointings using a coarse daily ephemeris.
    t=d.mjd.values
    days,idx=np.unique(t.astype(int),return_inverse=True)
    at=g.g.integrate(g.state,g.epoch,t.min()-4,g.epoch+2)
    tt=days+.5
    obs=earth(tt)
    x=at(tt)[:,:3]-obs
    x=at(tt-norm(x)/C)[:,:3]-obs
    delta=norm(unit(x)[idx]-vec(d.s_ra,d.s_dec))*AS
    cut=d[delta<1.05*3600].copy()
    if not len(cut):return cut
    ra,c,rho=g.predict(cut.mjd.values,site)
    center=vec(cut.s_ra,cut.s_dec)
    v=vec(*ra.T)
    diff=AS*np.einsum('nij,nj->ni',basis(center)[:,:2],v-center)
    cut['lon'],cut['lat']=ra.T
    cut['east'],cut['north']=diff.T
    cut['edge']=np.max(abs(diff),axis=1)/3600
    cut['sig']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    cut['minor']=np.sqrt(np.linalg.eigvalsh(c)[:,0])
    cut['c00'],cut['c01'],cut['c11']=c[:,0,0],c[:,0,1],c[:,1,1]
    return cut[cut.edge<.54].copy()


def run():
    d=survey()
    parts=[]
    for label,g,V in trials():
        a=overlaps(d,g)
        if not len(a):continue
        a['tile']=a.index
        a['name']=label
        a['V']=V
        a['margin']=a.abmaglim+a['filter'].str[0].map(offset)-V
        print(label,len(a),'expected V',round(V,2),'best margin',round(a.margin.max(),2),'best error',round(a.sig.min(),2),flush=True)
        parts.append(a)
    z=pd.concat(parts,ignore_index=True)
    z.to_csv(base/'earlier.csv',index=False)
    print(z.nlargest(14,'margin')[['tile','name','mjd','filter','edge','sig','minor','margin']].round(3).to_string(index=False))


if __name__=='__main__':run()
