"""Replay and cross-predict early seasons of a known Rubin object with a three-site fit."""
from rubin_deep import *
from pathlib import Path
from stripe_deep import analyze
from astropy.time import Time

def freeze(label,tag):
    d=cached(label)
    d.to_csv(saved/f'{tag}-cones.csv',index=False)
    n,l,worst,j,g,y=predict(label,d)[0]
    x=vst(survey(),g,label)
    x.to_csv(saved/f'{tag}-atlas.csv',index=False)
    near=x[x.sep<1.]
    refs=[]
    for u in near.itertuples():
        z=analyze(u)
        if len(z):refs.append(z)
    if refs:pd.concat(refs,ignore_index=True).to_csv(saved/f'{tag}-stack.csv',index=False)
    return d,x

def offsets(g,m):
    p,c,_=g.predict(m['mjd'],m['code'])
    return AS*norm(vec(*p.T)-vec(m['ra'],m['dec'])),np.sqrt(np.linalg.eigvalsh(c)[:,1])

def summary(label='2025 NB192',tag='NB192',live=False):
    if live:d,x=freeze(label,tag)
    else:
        d=pd.read_csv(saved/f'{tag}-cones.csv')
        x=pd.read_csv(saved/f'{tag}-atlas.csv')
    x=x[x.sep<1.].copy()
    old,f=baseline(label)
    n,l,worst,j,g,y=predict(label,d)[0]
    print('name',label,'nights',n,'W84 detections',len(y),'VST matches',len(x))
    h=ground(y)
    r=ground(x.rename(columns={'mjd':'mid'}))
    r['code']=site.encode()
    if len(r):
        print('VST excluded',np.round(offsets(g,r),4))
        m=solve(np.r_[old,r],f.state,f.epoch)
        print('DECam excluded',np.round(offsets(m,h),4))
    p=np.r_[old,h,r]
    fit=solve(p,g.state,f.epoch)
    years=Time(p['mjd'],format='mjd').datetime
    print('joint',len(p),'start',min(years),'end',max(years),'span',np.ptp(p['mjd']),'rms',fit.rms,'max',max(norm(fit.res)))
    print('state',fit.epoch,fit.state,'errors',np.sqrt(np.diag(fit.cov)))
    print('orbit',{k:round(float(v),6) for k,v in elements(fit.state).items()})
    samples=np.random.default_rng(470).multivariate_normal(fit.state,fit.cov,size=1000)
    stats=pd.DataFrame([elements(s) for s in samples])
    print('formal std',stats[['r','q','a','inc']].std().to_dict())
    yr=np.array([u.year for u in years])
    rows=[]
    for t in sorted(set(yr)):
        y=yr==t
        u=solve(p[~y],fit.state,fit.epoch)
        err,sig=offsets(u,p[y])
        print('omit',t,'n',sum(y),'max',err.max(),'rms',np.mean(err**2)**.5,'major',max(sig))
        aa=pd.DataFrame(dict(time=p['mjd'][y],site=np.char.decode(p['code'][y]),ra=p['ra'][y],dec=p['dec'][y],
            year=t,residual=norm(fit.res)[y],miss=err,sigma=sig))
        rows.append(aa)
    z=pd.concat(rows,ignore_index=True)
    if live:
        z.to_csv(saved/f'{tag}-years.csv',index=False)
        pd.DataFrame(fit.cov,columns=cols).to_csv(saved/f'{tag}-cov.csv',index=False)
        pd.DataFrame([dict(name=label,epoch=fit.epoch,**dict(zip(cols,fit.state)))]).to_csv(saved/f'{tag}-joint.csv',index=False)
    else:
        a=pd.read_csv(saved/f'{tag}-years.csv')
        assert np.allclose(a.miss,z.miss,atol=.001)
    return fit

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--name',default='2025 NB192')
    p.add_argument('--tag',default='NB192')
    z=p.parse_args()
    summary(z.name,z.tag,z.freeze)
