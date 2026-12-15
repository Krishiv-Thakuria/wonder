"""Propagate the dominant shared orbit uncertainties through seven unused PS1 nights."""
import decam_panfollow as follow
from decam_panfollow import *
from season_fifth import negative
from numpy.polynomial.chebyshev import chebvander2d
extra=[56387,56525,56543,56544]
here=Path('measurements')/'galactic-check'
def modes(m,frames):
    t=np.array([x.t for x in frames])
    a=tdb(t);o=observer(t,'F51')
    u,du,_=m.evaluate(m.state,a,o)
    j=np.einsum('nij,njk->nik',basis(u)[:,:2],du)*AS
    l=np.linalg.cholesky(m.cov)
    q,s,v=np.linalg.svd((j@l).reshape(-1,6),full_matrices=False)
    # Fix the arbitrary SVD signs for repeatability.
    v*=np.sign(v[np.arange(6),abs(v).argmax(axis=1)])[:,None]
    print('rms projected modes',np.round(s/np.sqrt(len(t)),4),flush=True)
    weights=np.sqrt(np.sum((j@l@v.T)**2,axis=1)).max(axis=0)
    grid=[np.arange(-int(np.ceil(w*3.1/.28)),int(np.ceil(w*3.1/.28))+1)*.28/w for w in weights[:2]]
    par=np.stack(np.meshgrid(*grid),axis=-1).reshape(-1,2)
    par=par[norm(par)<3.11]
    transform=l@v[:2].T
    print('2d grid',len(par),'rms beyond two',round(np.sqrt(np.sum(s[2:]**2)/len(t)),3),flush=True)
    # Interpolate projected coordinates of nonlinear gravity integrations.
    # The same interpolation on training epochs enforces compatibility with R209.
    d=base()
    count=d.groupby(d.mjd.astype(int)).mjd.transform('size').to_numpy()
    sig=np.where(d.code=='W84',np.sqrt(.10**2+.035**2*count),.16)
    c=vec(d.ra,d.dec)
    centers=np.vstack([u,c])
    axes=basis(centers)[:,:2]
    t0=np.r_[a,tdb(d.mjd.to_numpy())]
    o0=np.vstack([o,observer(d.mjd.to_numpy(),d.code.to_numpy())])
    def project(z):
        rays=m.evaluate(m.state+transform@z,t0,o0)[0]
        return AS*np.einsum('nij,nj->ni',axes,rays-centers)/np.sum(rays*centers,axis=1)[:,None]
    nodes=3.12*np.cos(np.arange(6)*np.pi/5)
    xy=np.stack(np.meshgrid(nodes,nodes),axis=-1).reshape(-1,2)
    def poly(q):return chebvander2d(q[:,0]/3.12,q[:,1]/3.12,[5,5])
    coefficients=np.linalg.solve(poly(xy),np.array([project(z).ravel() for z in xy]))
    def approx(v):return (poly(v)@coefficients).reshape(len(v),len(t0),2)
    test=np.random.default_rng(1970).uniform(-3.11,3.11,(15,2))
    worst=np.max(norm(approx(test)-np.array([project(z) for z in test])))
    print('validation arcsec',worst,flush=True)
    assert worst<.003
    zero=norm(par).argmin()
    dx=approx(par)
    chi=np.sum((dx[:,len(t):]/sig[None,:,None])**2,axis=(1,2))
    ok=negative(m.state+par@transform.T)&(chi<chi[zero]+10.)
    print('compatible',ok.sum(),'nominal chi-square',chi[zero],flush=True)
    return np.stack(lonlat(u),-1),par[ok],dx[ok,:len(t)],transform
def combine(data,frames):
    # Limit the influence of any single night, especially in the crowded April field.
    v=[]
    dates=np.array([int(x.t) for x in frames])
    for night in sorted(set(dates)):
        y=data[...,dates==night]
        count=np.isfinite(y).sum(axis=-1)
        power=np.nansum(np.clip(y,-3.5,3.5),axis=-1)/np.sqrt(np.maximum(1,count))
        v.append(np.where(count>0,np.clip(power,-3.,3.),np.nan))
    a=np.stack(v,axis=-1)
    n=np.isfinite(a).sum(axis=-1)
    score=np.nansum(a,axis=-1)/np.sqrt(np.maximum(n,1))
    return np.where(n>=4,score,-np.inf),a
def search(frames,m,n=256):
    rd,par,dx,transform=modes(m,frames)
    rng=np.random.default_rng(7752)
    # Compare to identical scans shifted in the same tangent direction at every epoch.
    phi=rng.uniform(0.,2*np.pi,n)
    shift=np.r_[np.zeros((1,2)),rng.uniform(7,22,(n,1))*np.column_stack([np.cos(phi),np.sin(phi)])]
    rows=[]
    for j in range(0,len(shift),8):
        off=shift[j:j+8]
        sampledata=[]
        for x,q,d in zip(frames,rd,dx.transpose((1,0,2))):
            sky=unproject((d[None,:,:]+off[:,None,:]).reshape(-1,2),q)
            pix=x.w.all_world2pix(sky,0)
            sampledata.append(sample(x,pix).reshape(len(off),-1))
        values=np.stack(sampledata,axis=-1)
        z,a=combine(values,frames)
        for i in range(len(off)):
            k=np.argmax(z[i])
            if not j and not i:
                zero=norm(par).argmin()
                print('center nights',np.round(a[i,zero],2),'score',z[i,zero],flush=True)
                print('peak nights',np.round(a[i,k],2),'score',z[i,k],'par',par[k],flush=True)
                st=m.state+transform@par[k]
                forecast=predict_may(st)
                t=np.array([x.t for x in frames])
                p=m.evaluate(st,tdb(t),observer(t,'F51'))[0]
                y=np.stack(lonlat(p),axis=-1)
                error=AS*norm(p-np.array([vec(*unproject(d[None,:],q)[0]) for d,q in zip(dx[k],rd)]))
                x0=np.array([sample(x,x.w.all_world2pix(b[None,:],0))[0] for b,x in zip(y,frames)])
                score,powers=combine(x0,frames)
                print('full propagation discrepancy',round(max(error),4),'arcsec, score',score,'nights',np.round(powers,2),flush=True)
                assert max(error)<.003
                print('peak elements',elements(st),flush=True)
            rows.append(dict(dx=off[i,0],dy=off[i,1],first=par[k,0],second=par[k,1],peak=z[i,k],usable=np.isfinite(a[i,k]).sum()))
    u=pd.DataFrame(rows)
    control=u.iloc[1:]
    print('equal or better',sum(control.peak>=u.peak.iat[0]),'of',sum(np.isfinite(control.peak)),flush=True)
    return u,forecast
def predict_may(st):
    d=pd.read_csv(Path('measurements')/'galactic2013'/'windows.csv').query('night==56417').copy()
    d=d[['expnum','mid']].sort_values('mid')
    for label in ['short','long','peak']:
        model=solution('long' if label=='long' else 'short')
        if label=='peak':model.state=st
        y,c,_=model.predict(d.mid.to_numpy(),'W84')
        d[label+'ra'],d[label+'dec']=y.T
        if label!='peak':d[label+'sig']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    return d
def run(freeze,n):
    if freeze:
        follow.archive,follow.days=here,extra
        follow.capture_test()
    a=[x for day in extra for x in holds(day,here,False)]
    b=[x for day in days for x in holds(day,archive,False)]
    print('frames',len(a),len(b))
    for label in ['short','long']:
        print(label)
        fixed(a,solution(label))
    q,forecast=search(sorted(a+b,key=lambda f:f.t),solution('short'),n)
    p=here/'scans.csv'
    print('May',forecast.iloc[0].round(7).to_dict(),flush=True)
    if freeze:
        q.to_csv(p,index=False)
        forecast.to_csv(here/'may.csv',index=False)
    else:
        np.testing.assert_allclose(forecast,pd.read_csv(here/'may.csv'),rtol=0,atol=1e-6)
        ref=pd.read_csv(p)
        np.testing.assert_allclose(q.peak,ref.peak.iloc[:len(q)],atol=.006)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--controls',type=int,default=512)
    a=p.parse_args()
    run(a.freeze,a.controls)
