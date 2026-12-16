"""Use single Rubin alerts on nights separated from the motion fits as a blind test."""
from rubin_decadays import *
from rubin_decadrift import read

class Visits:
    def __init__(self):
        x=read()
        self.xy=vec(x.ra,x.dec)
        self.tree=cKDTree(self.xy)
        self.epochs,self.k=np.unique(x.utc,return_inverse=True)
        self.times=tdb(self.epochs)
        self.obs=observer(self.epochs,'X05',True)
        self.x=x
        self.V=x.V.to_numpy()
        self.t=x.utc.to_numpy()
        self.vectors=[]
        for n in np.unique((x.utc-.6).astype(int)):
            lo,hi=np.searchsorted(self.t,[n+.6,n+1.6])
            self.vectors.append((lo,hi,self.k[(lo+hi)//2]))
        print('independent alert times',len(self.epochs),'nights',len(self.vectors),flush=True)

    def predict(self,f,r):
        inds=np.unique(np.array([i for _,_,i in self.vectors]))
        times=self.times[inds]
        o=self.obs[inds]
        at=f.g.integrate(f.state,f.epoch,self.times.min()-7,self.times.max()+2)
        def where(t,o):
            lag=t
            for _ in range(3):
                pos=at(lag)[:,:3]-o
                lag=t-norm(pos)/C
            return unit(pos)
        pos=where(times,o)
        candidates=[]
        for (lo,hi,k),direction in zip(self.vectors,pos):
            if np.min(abs(f.t-self.times[k]))<.72:continue
            # An angular speed of 8 arcsec/hour for 24 hours plus 90 arcsec margin.
            nearby=self.tree.query_ball_point(direction,285./AS)
            ii=[l for l in nearby if lo<=l<hi and abs(self.V[l]-r.V)<1.3]
            if ii:candidates.extend(ii)
        if not candidates:return
        idx=np.array(candidates)
        k,ix=np.unique(self.k[idx],return_inverse=True)
        z=where(self.times[k],self.obs[k])[ix]
        ii=idx[norm(z-self.xy[idx])*AS<89.]
        if not len(ii):return
        k,ix=np.unique(self.k[ii],return_inverse=True)
        m,cov,_=f.predict(self.epochs[k],'X05')
        x=self.x.iloc[ii].copy()
        u=vec(*m.T)[ix]
        delta=AS*np.einsum('nij,nj->ni',basis(u)[:,:2],self.xy[ii]-u)
        x['formal']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])[ix]
        x['gap']=np.minimum(abs(tdb(x.utc.to_numpy())-f.t.min()),abs(tdb(x.utc.to_numpy())-f.t.max()))
        prec=np.linalg.inv(cov[ix]+np.eye(2)*np.hypot(x.sig.to_numpy(),.075)[:,None,None]**2)
        x['trial']=r.trial
        x['diff']=abs(x.V-r.V)
        frames=[]
        for label,shift in enumerate([(0,0),(54,0),(-54,0),(0,54),(0,-54)]):
            x['sep']=norm(delta-shift)
            x['scaled']=np.sqrt(np.einsum('ni,nij,nj->n',delta-shift,prec,delta-shift))
            x['control']=label
            y=x[(x.scaled<5.)&(x.sep<31.)]
            if len(y):frames.append(y.copy())
        if not frames:return
        out=pd.concat(frames,ignore_index=True)
        other=self.tree.query_ball_point(vec(out.ra,out.dec),.6/AS)
        out['repeat']=[np.count_nonzero(abs(self.t[idx]-date)>1.25) for idx,date in zip(other,out.utc)]
        return out

def check():
    d=pd.read_csv(w/'trials.csv')
    v=pd.read_csv(w/'alerts.csv.gz')
    k=pd.read_csv(w/'prior.csv')
    known=set(k[k.rough<1.5].cluster)
    d['trial']=d.index
    t=d[~d.prior&~d.earlier&~d.start.isin(known)&~d.end.isin(known)].copy()
    t['rank']=t.rate+.3*t.H+.15*np.log(t.days)-np.log(t.n)
    t=t.sort_values('rank')
    print('initial motions',len(d),'new trials',len(t),flush=True)
    obs={k:x for k,x in v.groupby('cluster')}
    g=Gravity(60600.,61600.)
    pool=Visits()
    results=[]
    hits=[]
    for i,r in t.iterrows():
        if stop():break
        x=pd.concat([obs[r.start],obs[r.end]],ignore_index=True)
        f=Fit(x.mjd,'X05',x.ra,x.dec,x.sig,epoch=r.epoch)
        f.g=g
        try:f.solve(r[statecols].to_numpy(float))
        except (ValueError,ArithmeticError,RuntimeError,np.linalg.LinAlgError):continue
        el=elements(f.state)
        H=r.V-5*np.log10(el['r']*norm(f.state[:3]-f.obs).mean())
        chi=chi2.sf(f.chi2,2*len(x)-6)
        term=chi>.001 and el['q']>14. and el['e']<1 and el['r']>27
        results.append(dict(trial=i,start=r.start,end=r.end,n=len(x),days=r.days,epoch=f.epoch,
            **dict(zip(statecols,f.state)),**el,H=H,V=r.V,rms=f.rms,p=chi,eligible=term))
        if term:
            h=pool.predict(f,r)
            if h is not None:
                hits.append(h)
                a=pd.concat(hits,ignore_index=True)
                a.to_csv(w/'extra.csv.gz',index=False)
                b=h[(h.control==0)&(h['repeat']==0)]
                if len(b):print('predicted',i,r.start,r.end,round(H,2),'n',len(b),'gap',round(b.gap.max(),2),'closest',round(b.sep.min(),3),flush=True)
        if len(results)%60==0:
            pd.DataFrame(results).to_csv(w/'fits.csv',index=False)
            print('fits',len(results),'eligible',sum(h['eligible'] for h in results),flush=True)
    pd.DataFrame(results).to_csv(w/'fits.csv',index=False)
    if hits:
        a=pd.concat(hits,ignore_index=True)
        print(a[a['repeat']==0].groupby('control').gap.agg(['size','max']))
if __name__=='__main__':check()
