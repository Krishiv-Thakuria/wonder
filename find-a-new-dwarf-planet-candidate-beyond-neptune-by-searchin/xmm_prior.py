"""Screen archived isolated observations along each XMM short arc and re-fit."""
from xmm_paths import *
from scipy.interpolate import CubicSpline
from sky import basis,rows
from orbit import Gravity

def candidates(g,source):
    t=np.arange(49300.,61410.)
    co,c,_=g.predict(t,'500')
    axis=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    path=CubicSpline(t,vec(*co.T))
    obs=[]
    for offset in range(0,len(source),250000):
        a=source[offset:offset+250000]
        v=a[(a['mjd']>=t[0])&(a['mjd']<t[-1])]
        u=v['mjd']
        if not len(u):continue
        dif=AS*norm(path(u)-vec(v['ra'],v['dec']))
        # Geocentric and nonlinear margin. The ellipse estimate is only
        # a first-order screen at long extrapolations.
        cap=np.interp(u,t,axis)
        obs.append(v[dif<6*cap+8.])
    a=np.concatenate(obs)
    print('coarse matches',len(a),'of',len(source),flush=True)
    if not len(a):return pd.DataFrame()
    co,c,_=g.predict(a['mjd'],a['code'])
    p=vec(*co.T)
    xy=AS*np.einsum('nij,nj->ni',basis(p)[:,:2],vec(a['ra'],a['dec'])-p)
    w,v=np.linalg.eigh(c)
    xy2=np.einsum('ni,nij->nj',xy,v)
    r2=np.sum(xy2**2/(w+.32**2),axis=1)
    idx=(r2<36.)
    d=pd.DataFrame({k:a[k][idx] for k in ('mjd','ra','dec','mag','line')})
    for k in ('name','code','band'):d[k]=np.char.strip(np.char.decode(a[k][idx]))
    d['sep']=norm(xy)[idx]
    d['sigma']=np.sqrt(w[idx,1])
    d['z']=np.sqrt(r2[idx])
    return d.sort_values('z')

def trial(key):
    d,r=read(key)
    g=force(d,r)
    g.g=Gravity(49295.,61415.)
    z=candidates(g,rows())
    print('prior',key,len(z),flush=True)
    if not len(z):return
    z.to_csv(xmm/f'prior-{key}.csv',index=False)
    print(z.head(5).round(3).to_string(index=False),flush=True)
    print('repeated',z.name.value_counts().head(4).to_dict(),flush=True)
    return repeat(z,g,d)

def repeat(z,g,d):
    # Keep the whole named group or none of it. A row with a missing
    # magnitude must not rescue an otherwise bright tracklet. This still
    # operates on the ellipse subset. See rubin_intact for full retrieval.
    bright=(z.mag>0.)&(z.mag<=20.)
    best=z[~bright.groupby(z.name).transform('any').fillna(True)]
    n=0
    kept=0
    for label,b in best.groupby('name'):
        if len(b)<2:continue
        n+=1
        y=pd.concat([d[['utc','ra','dec']].assign(code='X05'),b[['mjd','ra','dec','code']].rename(columns={'mjd':'utc'})])
        sig=np.r_[np.repeat(.15,len(d)),np.repeat(.3,len(b))]
        f=Fit(y.utc,y.code,y.ra,y.dec,sig,epoch=g.epoch)
        try:f.solve(g.state)
        except (np.linalg.LinAlgError,ValueError):continue
        e=elements(f.state)
        if f.rms<.3 and max(norm(f.res))<1.0 and e['a']>0:
            kept+=1
            print('combined',label,len(b),np.ptp(y.utc),f.rms,e['r'],e['a'],flush=True)

    print('groups tested',n,'accepted',kept,flush=True)
    return kept

if __name__=='__main__':
    for k in (0,1):trial(k)
