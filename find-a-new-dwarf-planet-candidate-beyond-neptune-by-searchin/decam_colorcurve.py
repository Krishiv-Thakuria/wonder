"""Solve for parallax and motion around a single high-significance visit."""
from decam_colorarc import *
from itertools import combinations
def search_arc(y,r):
    mags=y[[b+'mag' for b in colors]].to_numpy()
    errs=y[[b+'err' for b in colors]].to_numpy()
    v=np.where((mags<26.)&(errs>0)&(errs<.32),mags+np.array(list(colors.values())),np.nan)
    y=y[np.isfinite(v).any(axis=1)].copy()
    y['V']=np.nanmedian(v[np.isfinite(v).any(axis=1)],axis=1)
    y=y[(abs(y.V-r.V)<1.18)&(abs(y.mjd-r.mjd)>.43)].copy().reset_index(drop=True)
    if not len(y):return
    # A short start-to-midtime correction for screening. Recover exact times before fitting.
    y['mid']=y.mjd+.00065
    dt=(y.mid.to_numpy()-r.mjd)*24.
    B=basis(vec(r.ra,r.dec))
    p=vec(y.ra,y.dec)@B.T
    h=AS*p[:,:2]/p[:,2:]
    t,ix=np.unique(y.mid.to_numpy(),return_inverse=True)
    obs=observer(np.r_[r.mjd,t],'W84')@B.T
    b=AS*(obs[1:,:2][ix]-obs[0,:2])-h*obs[1:,2][ix,None]
    vi=np.array([r.vx,r.vy])
    reflex=np.array([r.dx,r.dy])
    possible=np.zeros(len(y),bool)
    cost=np.full(len(y),np.inf)
    estimate=np.zeros(len(y))
    for g in np.linspace(1./800.,1./28.,166):
        vel=(h+b*g)/dt[:,None]
        esc=AS*np.sqrt(2*SYSTEM*g)*g/24.
        pred=(vel+reflex*g)/(1.-g*obs[0,2])
        chi=norm(pred-vi)/np.hypot(r.err,.06)
        ok=(norm(vel)<1.11*esc+.055)&(chi<3.7)
        update=ok&(chi<cost)
        cost[update]=chi[update]
        estimate[update]=1/g
        possible|=ok
    y['chi']=cost
    y['rho']=estimate
    a=y[possible].copy()
    print(r.id,'pair candidates',len(a),'of',len(y),'nights',a.mjd.astype(int).nunique(),flush=True)
    if len(a)<2:return
    chunks=[]
    ix=a.index.to_numpy()
    for start in range(0,len(a),96):
        ii,jj=np.nonzero(np.arange(start,min(start+96,len(a)))[:,None]<np.arange(len(a))[None,:])
        i,k=ix[ii+start],ix[jj]
        good=(abs(dt[i]-dt[k])>12)&(abs(y.V.to_numpy()[i]-y.V.to_numpy()[k])<1.07)
        i,k=i[good],k[good]
        j=np.abs(dt[k])>np.abs(dt[i])
        i,k=np.where(j,k,i),np.where(j,i,k)
        ratio=(dt[k]/dt[i])[:,None]
        dh=h[k]-h[i]*ratio
        db=b[k]-b[i]*ratio
        g=-np.sum(dh*db,axis=1)/np.maximum(1.,norm(db)**2)
        g=np.clip(g,1./800.,1./28.)
        vel=(h[i]+b[i]*g[:,None])/dt[i,None]
        pred=(vel+reflex*g[:,None])/(1.-g*obs[0,2])[:,None]
        chi=norm(pred-vi)/np.hypot(r.err,.055)
        esc=AS*np.sqrt(2*SYSTEM*g)*g/24.
        miss=norm(dh+db*g[:,None])
        # Perspective from a possible line-of-sight velocity over this interval.
        tol=.95+esc*abs(dt[k])/AS*norm(h[k]-h[i])
        ok=(norm(vel)<1.06*esc+.029)&(miss<tol)&(chi<3.5)
        q=pd.DataFrame(dict(first=r.id,second=y.id.to_numpy()[i],third=y.id.to_numpy()[k],t1=r.mjd,t2=y.mid.to_numpy()[i],
                 t3=y.mid.to_numpy()[k],v2=y.V.to_numpy()[i],v3=y.V.to_numpy()[k],radius=1/g,H=r.V+10*np.log10(g),
                 error=miss,sig=chi,ratio=norm(vel)/esc,base=norm(db)*g))
        chunks.append(q[ok])
    q=pd.concat(chunks,ignore_index=True).sort_values(['sig','error'])
    print('triples',len(q),'bright',sum(q.H<5.5),flush=True)
    if len(q):print(q.head(4).round(3).to_string(index=False),flush=True)
    return q
def run(days):
    a=pd.read_csv(work/'strong.csv').set_index('id',drop=False)
    folder=work/'arc'
    for f in sorted(folder.glob(f'*-{days}.csv.gz')):
        out=f.with_suffix('').with_suffix('.arcs.csv')
        if out.exists():continue
        r=a.loc[f.name.split('-')[0]]
        q=search_arc(pd.read_csv(f),r)
        if q is not None:q.to_csv(out,index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--days',type=int,default=17)
    run(p.parse_args().days)
