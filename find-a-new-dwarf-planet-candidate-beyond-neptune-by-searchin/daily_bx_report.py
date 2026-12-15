"""Recompute the BX15 search, omitted-night errors, and spatial null tests."""
from daily_bx_check import *
from sky import elements
from known import intersections
def load(freeze=False):
    if freeze:
        w,b,z,g=base(name)
        p=get()
        b.to_csv(dest/'bx-original.csv',index=False)
        p.to_csv(dest/'bx-search.csv.gz',index=False,compression={'method':'gzip','mtime':0})
        a=filter_visits(p,g)
        hits=a[a.use]
        match=[]
        for f in w.glob('ps1-*.csv.gz'):
            part=pd.read_csv(f)
            if not len(part):continue
            near=cKDTree(vec(hits.ra,hits.dec)).query(vec(part.ra,part.dec))[0]*AS
            match.append(part[near<.65])
        pd.concat(match,ignore_index=True).drop_duplicates('detectID').to_csv(dest/'bx-neighbors.csv',index=False)
        plan=pd.read_csv(w/'warps.csv')
        plan=plan[plan.order==0].copy()
        plan['query']=plan.day.apply(lambda d:(w/f'ps1-{d}.csv.gz').exists())
        plan.to_csv(dest/'bx-plan.csv',index=False)
    z=pd.read_csv(dest/'fresh-states.csv').set_index('label').loc[name]
    b=pd.read_csv(dest/'bx-original.csv')
    p=pd.read_csv(dest/'bx-search.csv.gz')
    g=Fit(b.mjd,b.code,b.ra,b.dec,.40,epoch=z.epoch,limits=(54500.,61600.)).solve(z[cols].to_numpy(float))
    a=filter_visits(p,g)
    s=a[a.use].sort_values('z').drop_duplicates('obsTime').sort_values('obsTime')
    return b,z,g,a,s
def controls(a,g):
    t,ix=np.unique(a.obsTime,return_inverse=True)
    pos,c,_=g.predict(as_utc(t),'F51')
    v=vec(*pos.T)
    y=AS*np.einsum('nij,nj->ni',basis(v)[:,:2][ix],vec(a.ra,a.dec)-v[ix])
    sel=(a.V.between(20.9,23.3)&(a.psfQfPerfect>.80)&(a.psfFlux/a.psfFluxErr>4.5)).to_numpy()
    rng=np.random.default_rng(67992)
    theta=rng.uniform(0,2*np.pi,4096)
    shift=np.r_[[[0.,0.]],np.sqrt(rng.uniform(6.**2,15.**2,len(theta)))[:,None]*np.c_[np.cos(theta),np.sin(theta)]]
    score=np.zeros((len(shift),2),int)
    for day,k in a.groupby(a.obsTime.astype(int)).indices.items():
        j=k[sel[k]]
        if not len(j):continue
        err=y[j,None,:]-shift[None,:,:]
        miss=norm(err)
        chi=np.einsum('nki,nij,nkj->nk',err,np.linalg.inv(c+np.eye(2)*.18**2)[ix[j]],err)
        ok=(miss<3.5)&(chi<16)
        score[:,0]+=np.any(ok,axis=0)
        score[:,1]+=np.any(ok&(miss<.60),axis=0)
    for n,x in zip(['cut','within 0.60'],score.T):
        print(n,'nights',x[0],'shifted mean',round(x[1:].mean(),4),'max',max(x[1:]),'as many',sum(x[1:]>=x[0]),flush=True)
    return score
def run(freeze=False,prior=False):
    b,z,g,a,s=load(freeze)
    plan=pd.read_csv(dest/'bx-plan.csv')
    print('visits',len(plan),'queries',sum(plan['query']),'returned dates',a.obsTime.astype(int).nunique(),'sources',len(a))
    print('original',len(b),np.ptp(b.mjd),g.rms)
    x=controls(a,g)
    assert x[0,0]==s.obsTime.astype(int).nunique()
    f=fit(b,z,s)
    print('joint',len(b)+len(s),max(b.mjd)-min(s.utc),'RMS',round(f.rms,4),'r',round(elements(f.state)['r'],3),flush=True)
    near=pd.read_csv(dest/'bx-neighbors.csv')
    for day in s.obsTime.astype(int).unique():
        pick=s.obsTime.astype(int)==day
        q=filter_visits(s[pick],fit(b,z,s[~pick]))
        s.loc[pick,'withheld']=q.miss
    for k,r in s.iterrows():
        m=AS*norm(vec(near.ra,near.dec)-vec(r.ra,r.dec))
        s.loc[k,'other_days']=sum((m<.65)&(near.obsTime.astype(int)!=int(r.obsTime)))
    print(s[['detectID','utc','filterID','mag','V','psfQfPerfect','miss','sig','withheld','other_days']].round(4).to_string(index=False))
    if freeze:s.to_csv(dest/'bx-selected.csv',index=False)
    else:
        old=pd.read_csv(dest/'bx-selected.csv')
        assert np.array_equal(s.detectID,old.detectID)
        np.testing.assert_allclose(s.withheld,old.withheld,atol=.001)
    if prior:print(intersections(f.state,f.epoch).sort_values('sep').head())
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--prior',action='store_true')
    args=p.parse_args()
    run(args.freeze,args.prior)
