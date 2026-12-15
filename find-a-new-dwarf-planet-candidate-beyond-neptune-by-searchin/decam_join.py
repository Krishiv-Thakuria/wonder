"""Can a pair of NSC detections predict motion groups in two other seasons?"""
from parallax_sites import *
import decam_motion as dm,ztf_multi as zm
from rubin_rate import survey
from orbit import Fit,Gravity
from scipy.stats import chi2
from sky import elements
from daily_next import root as latest
out=dm.area/'mixed'
common=['name','code','mjd','ra','dec','V','lever','rms','S','vx','vy','speed','origin','uid']
def assemble(last):
    out.mkdir(parents=True,exist_ok=True)
    a,w=combined()
    a['origin']='ITF'
    groups=[a[(a.S>.55)&(a.speed<8)&a.V.between(15.,26.2)][common]]
    obs=[]
    n=len(a)
    def new(x,b):
        nonlocal n
        x=x.copy()
        x['uid']=np.arange(n,n+len(x))
        n+=len(x)
        assert x.name.is_unique
        groups.append(x[common])
        b=b[b.name.isin(x.name)].copy()
        b['uid']=b.name.map(x.set_index('name').uid)
        obs.append(b[['uid','mjd','ra','dec','V','source']])
    d=dm.combined()
    d['name']=d.id1+'+'+d.id2
    d['origin']='NSC'
    d['code']='W84'
    o=pd.concat([pd.DataFrame(dict(name=d.name,mjd=d['t'+k],ra=d['ra'+k],dec=d['dec'+k],V=d['m'+k],source=d['id'+k])) for k in '12'])
    new(d,o)
    x,_,b=survey(130,look=False)
    x=x[x.eligible].copy()
    x['S']=x.signif
    x['V']=x.mag
    x['origin']='Rubin'
    new(x,b.assign(name=b.oid.astype(str),mjd=b.utc,source=b.measurement_id.astype(str)))
    used=set()
    for i in range(last):
        if i==35:continue  # Field 35 did not complete before this sample was frozen.
        if (ROOT/'halt').exists() or (dm.area/'stop').exists():raise SystemExit
        if not (zm.work/f'{i:03d}.json').exists():continue
        x,y=zm.measure(i)
        z=zm.select(x)
        z=z[~z.oid.isin(used)].copy()
        used.update(z.id)
        z['origin']='ZTF'
        z['code']='I41'
        z['name']=z.oid
        z['S']=z.travel/np.maximum(.205,z.rms)
        new(z,y.assign(name=y.oid,source=y.candid.astype(str)))
    p=pd.concat(groups,ignore_index=True)
    o=pd.concat(obs,ignore_index=True)
    print('sample',p.origin.value_counts().to_dict(),'individual',len(o),flush=True)
    p.to_csv(out/'input.csv.gz',index=False)
    o.to_csv(out/'obs.csv.gz',index=False)
def scan():
    a=pd.read_csv(out/'input.csv.gz',dtype={'name':str,'code':str})
    p=prepare(a.sort_values('mjd').reset_index(drop=True))
    p['night']=p.mjd.astype(int)
    fn=library(out)
    parallax3.coords=mixedcoords
    parallax3.rates=mixedrates
    logs=[]
    output=[]
    for center,x,owned in boxes(p):
        if (ROOT/'halt').exists() or (dm.area/'stop').exists():return
        if np.ptp(x.mjd)<370 or not (x.origin=='NSC').any():continue
        order=np.argsort(mixedcoords(x,center)[:,0])
        x=x.iloc[order].reset_index(drop=True)
        q,n=search(fn,x,x.uid.isin(owned),center,'mixed',out,low=31.,high=865.,span=5690.,Hlim=6.75,loss=38.)
        mask=(x.origin.to_numpy()[q[keys3].to_numpy(int)]=='NSC').any(axis=1)
        z=seeds(q[mask],x,center)
        logs.append(dict(ra=center[0],dec=center[1],rows=len(x),involving=sum(mask),refined=len(z),
                      **dict(zip(['end','bound','third','window','orbit','motion'],n))))
        if len(z):output.append(z.assign(ra=center[0],dec=center[1]))
        if len(logs)%12==0:print('cells',len(logs),'orbit sets',sum(map(len,output)),flush=True)
    q=pd.DataFrame(logs)
    q.to_csv(out/'fields.csv',index=False)
    print(len(q),q.sum().to_dict(),flush=True)
    if output:
        y=pd.concat(output,ignore_index=True)
        y.to_csv(out/'seeds.csv.gz',index=False)
        print(y.codes.value_counts().head(10))
def restore():
    d=pd.read_csv(out/'input.csv.gz',dtype={'name':str,'code':str}).set_index('uid',drop=False)
    s=pd.read_csv(out/'seeds.csv.gz')
    ix=set(int(v) for v in ' '.join(s.ids).split())
    a,w=combined()
    m=a[a.uid.isin(ix)]
    t=pd.read_csv(out/'obs.csv.gz',dtype={'source':str})
    b=t[t.uid.isin(ix)].copy()
    if len(m):
        u=positions(m,w)
        u['source']=u.line.astype(str)
        b=pd.concat([b,u[b.columns]],ignore_index=True)
    b['code']=b.uid.map(d.code)
    b['name']=b.uid.map(d.name)
    b['origin']=b.uid.map(d.origin)
    b=b.sort_values('mjd').reset_index(drop=True)
    b.to_csv(out/'measurements.csv',index=False)
    return s,d,b
def solve(b,r,g):
    sig=b.origin.map(dict(NSC=.17,Rubin=.10,ZTF=.205,ITF=.20)).to_numpy()
    f=Fit(b.mjd,b.code.to_numpy(),b.ra,b.dec,sig,epoch=r.epoch)
    f.g=g
    return f.solve(r[cols].to_numpy(float))
def fitall():
    s,d,b=restore()
    g=Gravity(49000.,61800.)
    cat=Catalog(latest)
    results=[]
    for j,r in s.sort_values('loss').iterrows():
        if (ROOT/'halt').exists() or (dm.area/'stop').exists():return
        idx=list(map(int,r.ids.split()))
        u=b[b.uid.isin(idx)]
        try:f=solve(u,r,g)
        except (ValueError,np.linalg.LinAlgError):continue
        e=elements(f.state)
        p=chi2.sf(f.chi2,len(u)*2-6)
        H=np.nanmedian(u.V-5*np.log10(e['r']*norm(f.state[:3]-f.obs)))
        m=d.loc[idx]
        x=m[m.origin=='NSC'].iloc[0]
        label,gap=cat.near(x.mjd,'W84',x.ra,x.dec,1)[0]
        info=dict(trial=j,ids=r.ids,n=len(u),names=' '.join(m.name),sites=' '.join(m.origin),minS=min(m.S),H=H,
                    rms=f.rms,p=p,days=np.ptp(u.mjd),dV=np.nanmax(u.V)-np.nanmin(u.V),prior=label,sep=gap,epoch=f.epoch,**dict(zip(cols,f.state)),**e)
        results.append(info)
        if p>.005 and e['a']>0:print('fit',j,info['sites'],label,np.round([gap,e['r'],H,f.rms,p,info['dV']],3),flush=True)
    pd.DataFrame(results).to_csv(out/'fits.csv',index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--ztf',type=int,default=38)
    p.add_argument('--fit-all',action='store_true',help='slow gravitational refits even without a fourth visit')
    a=p.parse_args()
    assemble(a.ztf)
    scan()
    if a.fit_all and (out/'seeds.csv.gz').exists():fitall()
