"""Test whether stored short-baseline NSC proper motions admit bound distant objects."""
from decam_angular import *
from sky import observer,unit,lonlat,basis,SYSTEM
import parallax3 as pa
correction={'g':-.43,'r':.3,'i':.54,'z':.68,'vr':.1}
def convert(a):
    b=a.sort_values(['mjd','id']).drop_duplicates('id').reset_index(drop=True).copy()
    mags=pd.DataFrame({k:b[k+'mag']+v for k,v in correction.items()})
    mags=mags.where(mags<30.)
    b['V']=mags.median(axis=1)
    b['spread']=mags.max(axis=1)-mags.min(axis=1)
    b['bands']=mags.count(axis=1)
    b['scatter']=b[[k+'rms' for k in bands]].max(axis=1)
    b['mjd']+=.00065
    b['night']=(b.mjd-.6).astype(int)
    b['span']=b.deltamjd*24.
    b['vx']=b.pmra/8766000.
    b['vy']=b.pmdec/8766000.
    b['err']=np.maximum.reduce([b.pmraerr/8766000.,b.pmdecerr/8766000.,.085/b.span,np.full(len(b),.058)])
    b['lever']=.15/b.err
    b['rms']=.15
    b['sig']=np.hypot(b.vx,b.vy)/b.err
    return b
def screen(d):
    t=d.mjd.to_numpy()
    u=vec(d.ra,d.dec)
    o=observer(t,'W84',True)
    obs=(observer(t+.001,'W84',True)-observer(t-.001,'W84',True))/.048
    ref=-AS*np.einsum('nij,nj->ni',basis(u)[:,:2],obs)
    v=d[['vx','vy']].to_numpy()
    z=(o*u).sum(axis=1)[:,None]
    r=np.geomspace(29.,1050.,321)
    rho=np.sqrt(r*r-(o*o).sum(axis=1)[:,None]+z*z)-z
    dv=norm(v[:,None,:]-ref[:,None,:]/rho[:,:,None])
    esc=AS*np.sqrt(2*SYSTEM/r)/rho/24
    loss=(dv-esc)/d.err.to_numpy()[:,None]
    m=d.V.to_numpy()[:,None]-5*np.log10(r*rho)
    ok=loss<2.8
    return d.assign(ra0=ref[:,0],dec0=ref[:,1],lo=np.where(ok,r,np.inf).min(axis=1),
        hi=np.where(ok,r,0.).max(axis=1),best=r[dv.argmin(axis=1)],loss=loss.min(axis=1),
        hmin=np.where(ok,m,np.inf).min(axis=1),bright=np.where(m<5.8,loss,np.inf).min(axis=1))
def rates(x):
    q=convert(x)
    return pd.concat([screen(q.iloc[j:j+550]) for j in range(0,len(q),550)])
def normal(a):
    return a[(a.spread<1.38)&(a.scatter.fillna(0)<.63)&(a.sig>1.45)&(a.loss<2.8)&(a.nphot>=2)&(a.V<24.85)]
def report(a):
    b=normal(a)
    q=b[(b.sig>3.5)&(b.hmin<5.8)]
    print(len(a),'nights',a.night.nunique(),'compatible',len(b),'bright allowed',sum(b.hmin<5.8),'sig>3.5',len(q),'same band',sum(q.bands==1),flush=True)
    cols=['id','mjd','ndet','bands','span','V','vx','vy','sig','lo','best','hi','hmin','loss']
    print(pd.concat([b.nlargest(4,'sig'),q.nlargest(6,'sig'),a[a.id=='105974_8602']]).drop_duplicates('id')[cols].round(3).to_string(index=False),flush=True)
def getrates(i):
    w=work/f'{i:04d}'
    p=w/'rates.csv.gz'
    if p.exists():return pd.read_csv(p)
    a=pd.read_csv(w/'raw.csv.gz')
    if not len(a):return
    d=rates(a)
    d.to_csv(p,index=False)
    return d
def triples(a,w):
    b=normal(a)
    d=b[b.bright<3.].sort_values('mjd').reset_index(drop=True)
    if len(d)<3 or np.ptp(d.mjd.to_numpy())<370:return
    center=lonlat(unit(vec(d.ra,d.dec).mean(axis=0)))
    w.mkdir(exist_ok=True,parents=True)
    fn=pa.library(w)
    count=np.zeros(6,dtype='i8')
    out=[]
    for j in range(0,len(d),140):
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        own=np.arange(len(d))//140==j//140
        h,n=pa.search(fn,d,own,center,'W84',w,sigma=.15,low=33.,high=950.,span=3060.,Hlim=5.7,loss=24.)
        count+=n
        if len(h):out.append(pa.translate(h,d,center,'W84'))
    print('input',len(d),'triples',count.tolist(),flush=True)
    if not out:return
    z=pd.concat(out,ignore_index=True)
    ii=z[pa.keys3].to_numpy(int)
    z['power']=(d.sig.to_numpy()[ii]**2).sum(axis=1)
    z['weak']=d.sig.to_numpy()[ii].min(axis=1)
    z['dV']=np.ptp(d.V.to_numpy()[ii],axis=1)
    z['n']=d.ndet.to_numpy()[ii].sum(axis=1)
    z['l']=z.k
    z['V']=np.median(d.V.to_numpy()[ii],axis=1)
    d.to_csv(w/'selected.csv.gz',index=False)
    z.to_csv(w/'seeds.csv.gz',index=False)
    print('retained',len(z),'power>44',sum(z.power>44))
    print(z.sort_values('power',ascending=False)[['ids','radius','H','power','weak','dV','loss','n']].head(8).round(3).to_string(index=False))
    return z
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('fields',nargs='+',type=int)
    for i in p.parse_args().fields:
        a=getrates(i)
        if a is not None:
            print(i,flush=True)
            report(a)
            triples(a,work/f'{i:04d}')
