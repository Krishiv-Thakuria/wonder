"""Test proposed Rubin and DECam velocity links with individual positions and independent nights."""
from rubin_decaprior import *
from scipy.interpolate import CubicSpline

class Pool:
    def __init__(self):
        a=catalog().assign(code='W84')
        b=pd.read_csv(out/'clusters.csv.gz')
        b=b.assign(id='r'+b.cluster.astype(str),code='X05')
        self.table=pd.concat([d[['id','mjd','ra','dec','V','sig','vx','vy','err','code']] for d in [a,b]],ignore_index=True)
        d=self.table
        self.times=tdb(d.mjd.to_numpy())
        self.obs=observer(d.mjd.to_numpy(),d.code.to_numpy(),True)
        self.sky=vec(d.ra,d.dec)
        self.mag=d.V.to_numpy()
        self.tree=cKDTree(self.sky)
    def search(self,f,v,trial):
        window=self.tree.query_ball_point(f.v[0],.55)
        idx=np.array(window,dtype=int)
        dates=self.times[idx]
        near=(abs(dates-f.t.min())<.8)|(abs(dates-f.t.max())<.8)
        ii=idx[(~near)&(abs(self.mag[idx]-v)<1.4)]
        if not len(ii):return
        times=self.times[ii]
        grid=np.arange(times.min()-12,times.max()+32,16.)
        at=f.g.integrate(f.state,f.epoch,grid[0],grid[-1])
        model=CubicSpline(grid,at(grid)[:,:3])
        tt=times
        for _ in range(3):
            delta=model(tt)-self.obs[ii]
            tt=times-norm(delta)/C
        sep=AS*norm(unit(delta)-self.sky[ii])
        take=sep<205.
        if not take.any():return
        b=self.table.iloc[ii[take]].copy()
        dirs=self.sky[ii[take]]
        t=b.mjd.to_numpy()
        code=b.code.to_numpy()
        u,cov,r=f.predict(t,code)
        z=vec(*u.T)
        axes=basis(z)[:,:2]
        def residual(d):return AS*np.einsum('nij,nj->ni',axes,d)
        def point(dt):return unit(model(tdb(t+dt)-r/C)-observer(t+dt,code))
        rate=residual(point(.002)-point(-.002))/.096
        b['dv']=abs(v-b.V)
        b['rv']=norm(rate-b[['vx','vy']].to_numpy())/np.hypot(b.err,.045)
        b['trial']=trial
        b['major']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
        b['gap']=np.minimum(abs(tdb(t)-f.t.min()),abs(tdb(t)-f.t.max()))
        prec=np.linalg.inv(cov+.18**2*np.eye(2))
        h=residual(dirs-z)
        frames=[]
        for j,off in enumerate([(0,0),(108,0),(-108,0),(0,108),(0,-108)]):
            b['control']=j
            b['sep']=norm(h-off)
            b['scaled']=np.sqrt(np.einsum('ni,nij,nj->n',h-off,prec,h-off))
            q=b[(b.sep<91)&(b.scaled<6)&(b.rv<4.0)]
            if len(q):frames.append(q.copy())
        if frames:return pd.concat(frames,ignore_index=True)

def inputs_for(p):
    a,b,c=inputs(p)
    z=pd.read_csv(p/'tagged.csv.gz')
    x=pd.read_csv(p/'observations.csv.gz')
    y=pd.read_csv(p/'alerts.csv.gz')
    z=z[z.D.isna()&z.R.isna()&z.id.isin(x.objectid)].copy()
    shape=x.groupby('objectid').ratio.apply(lambda k:k.between(.50,1.7).mean())
    z['shape']=z.id.map(shape)
    for col in ['cluster','rel','n','sn','rms']:
        z['r'+col]=b.loc[z.rubin,col].to_numpy()
    z['key']=z.id+' '+z.rcluster.astype(str)
    z=z[(z['shape']>=.60)&(z.rrms<.21)&(z.rrel>=.46)]
    z=z.sort_values('rank')
    return z,x,y
def fit(r,a,b,g):
    x=pd.concat([a,b],ignore_index=True).sort_values('mjd')
    f=Fit(x.mjd,x.code.to_numpy(),x.ra,x.dec,x.sig,epoch=r.epoch)
    f.g=g
    f.solve(r[statecols].to_numpy(float))
    t=elements(f.state)
    d=dict(trial=r.trial,key=r.key,prior=r['rank'],n1=len(a),n2=len(b),shape=r['shape'],
        V1=a.V.median(),V2=b.V.median(),dV=abs(a.V.median()-b.V.median()),span=f.t.max()-f.t.min(),
        epoch=f.epoch,**dict(zip(statecols,f.state)),**t,rms=f.rms,maximum=max(norm(f.res)),
        chi=f.chi2,p=chi2.sf(f.chi2,2*len(x)-6),H=.5*(a.V.median()+b.V.median())-10*np.log10(t['r']))
    return f,d
def run(label,prior=None):
    p=out/label
    c,x,y=inputs_for(p)
    z=p/'fit.csv'
    results=pd.read_csv(z).to_dict('records') if z.exists() else []
    seen={r['key'] for r in results}
    if prior:
        prev=out/prior
        d,_,_=inputs_for(prev)
        seen.update(d.key)
        published=pd.read_csv(p/'published.csv')
        archival=pd.read_csv(p/'archival.csv')
        c=c[~c.rcluster.isin(published.cluster)&~c.id.isin(archival.id)]
    print('passes',len(c),'earlier',len(seen),'queue',sum(~c.key.isin(seen)),flush=True)
    pool=Pool()
    g=Gravity(55000.,62000.)
    hits=[]
    dest=p/'hits.csv'
    if dest.exists():hits=[pd.read_csv(dest)]
    aa={k:v for k,v in x.groupby('objectid')}
    bb={k:v for k,v in y.groupby('group')}
    for i,r in c[~c.key.isin(seen)].iterrows():
        if stop():break
        a=aa[r.id]
        b=bb[r.rubin]
        if len(a)<2 or not a.expnum.is_unique:continue
        try:f,d=fit(r,a,b,g)
        except (ValueError,np.linalg.LinAlgError,RuntimeError,ArithmeticError):continue
        results.append(d)
        if d['p']>.001 and d['q']>10 and d['e']<1 and d['H']<6.5 and d['dV']<1.17:
            match=pool.search(f,(d['V1']+d['V2'])/2,r.trial)
            if match is not None:
                hits.append(match)
                h=pd.concat(hits,ignore_index=True)
                h.to_csv(dest,index=False)
                print('match',r.trial,r.key,d['H'],h.control.value_counts().to_dict(),flush=True)
        if len(results)%30==0:
            pd.DataFrame(results).to_csv(z,index=False)
            print('checked',len(results),flush=True)
    if results:
        t=pd.DataFrame(results)
        t.to_csv(z,index=False)
        q=t[(t.p>.001)&(t.q>10)&(t.e<1)&(t.H<6.5)&(t.dV<1.17)]
        print('done',len(t),'searched',len(q),'bright',sum(q.H<5.65),flush=True)
if __name__=='__main__':run(*sys.argv[1:])
