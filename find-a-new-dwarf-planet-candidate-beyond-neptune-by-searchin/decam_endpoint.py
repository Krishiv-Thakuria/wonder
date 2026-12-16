"""Range scan through two mean positions with uncertain motion on either night."""
from decam_longstay import area
from canfind_profile import *
from sky import rows
from canfind_validate import rate
def motion(x,site='W84'):
    t=x.mjd.to_numpy()
    w=x.sig.to_numpy()**-2
    t0=np.average(t,weights=w)
    u=vec(x.ra,x.dec)
    a=unit(np.average(u,axis=0,weights=w))
    b=basis(a)[:2].T
    h=24*(t-t0)
    den=w@(h*h)
    v=AS*(u-a)@b
    c=h*w/den
    slope=c@v
    err=np.sqrt(max(1.,w@norm(v-slope*h[:,None])**2/max(1,2*len(x)-4))/den)
    return t0,a,slope,err,24*(c@observer(t,site))

def score(x,y,grid):
    # Select the smallest transverse speed consistent with the endpoints
    # at each trial distance. Keep a tolerance for nonzero radial velocity
    # and curvature over a long gap. This is a ranking step only.
    t0,u,slope,err,vo=motion(x)
    a=observer(np.array([t0]),'W84')[0]
    b=basis(u)[:2].T
    d=grid
    z=u@a
    rho=np.sqrt(d*d-a@a+z*z)-z
    r=a+rho[:,None]*u
    esc=np.sqrt(2*SYSTEM/d)
    t=y.mid.to_numpy()
    o=observer(t,y.code.to_numpy())
    v=vec(y.ra,y.dec)
    dt=t-t0
    out=[]
    for j in range(0,len(t),190):
        sl=slice(j,j+190)
        h=dt[sl,None,None]
        # Orthogonal projection onto the second line of sight.
        dr=r[None]-o[sl,None]
        s=v[sl,None]
        diff=s*np.sum(dr*s,axis=-1,keepdims=True)-dr
        vel=diff/h
        acc=-SYSTEM*r/d[:,None]**3
        vel-=.5*h*(acc-(acc*s).sum(axis=-1,keepdims=True)*s)
        speed=norm(vel)/esc
        m=AS*(vel-vo)@b/rho[:,None]/24
        dv=norm(m-slope)/err
        combined=dv**2+(np.maximum(0,speed-1.)/.05)**2
        ii=np.arange(len(speed));k=combined.argmin(axis=1)
        select=(ii,k)
        q=y.iloc[sl].copy()
        q['dist']=d[k]
        q['speed']=speed[select]
        q['dv']=dv[select]
        q['loss']=combined[select]
        q['H']=x.V.median()-5*np.log10(d[k]*rho[k])
        out.append(q)
    return pd.concat(out,ignore_index=True).sort_values('loss')

def candidates(x,days=3100,site='W84'):
    t0,u,slope,err,vo=motion(x)
    src=rows()
    take=[]
    for j in range(0,len(src),180000):
        s=src[j:j+180000]
        s=s[(s['code']==site.encode())&(abs(s['mjd']-t0)<days)&(abs(s['mjd']-t0)>.5)]
        if not len(s):continue
        gap=AS*norm(vec(s['ra'],s['dec'])-u)/3600.
        s=s[gap<3.6+abs(s['mjd']-t0)*.0046]
        if len(s):take.append(s)
    a=pd.DataFrame(np.concatenate(take))
    a['name']=a.name.str.decode('ascii').str.strip()
    a['night']=(a.mjd-.6).astype(int)
    a['code']=site
    a=a.drop_duplicates(['name','mjd'])
    mids=[]
    for (name,n),g in a.groupby(['name','night']):
        if len(g)<2 or np.ptp(g.mjd.to_numpy())<.003:continue
        y=g.assign(sig=.22)
        t,v,m,s,vel=motion(y,site)
        if norm(m)>6.+3*s:continue
        ra,dec=lonlat(v)
        mids.append(dict(id=name,night=n,ndet=len(g),mid=t,ra=ra,dec=dec,code=site,V=g.mag.median(),
                         vx=m[0],vy=m[1],err=s))
    return a,pd.DataFrame(mids)

def scan(p,lower,upper):
    x=pd.read_csv(p/'motion.csv')
    grid=1/np.linspace(1/lower,1/upper,901)
    if (p/'others.csv.gz').exists():
        a=pd.read_csv(p/'others.csv.gz')
        y=pd.read_csv(p/'plan.csv')
        j=abs(a.mjd.to_numpy()[:,None]-y.mjd.to_numpy()).argmin(axis=1)
        mid=a.mjd+y.exptime.to_numpy()[j]/172800.
        u=score(x,a.assign(mid=mid,code='W84'),grid)
        print('NSC',len(u),'loss < 9',sum(u.loss<9),'multiple',sum((u.loss<9)&(u.ndet>=3)))
        print(u[['id','ndet','mid','dist','speed','dv','loss','H']].head(8).round(3).to_string(index=False))
        u.to_csv(p/'endpoints.csv',index=False)
    a,d=candidates(x)
    print('nearby W84 ITF',len(a),'groups',len(d),flush=True)
    if not len(d):return
    q=score(x,d,grid)
    q.to_csv(p/'historical.csv',index=False)
    z=q[q.loss<18]
    a[a.name.isin(z.id)].to_csv(p/'historical-raw.csv.gz',index=False)
    print('loss < 9',sum(q.loss<9),'multiple',sum((q.loss<9)&(q.ndet>=3)))
    print(z[['id','ndet','mid','V','dist','speed','dv','loss','H']].head(8).round(3).to_string(index=False))
if __name__=='__main__':scan(area/'4'/'106231_13010',35.,240.)
