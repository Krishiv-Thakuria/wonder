"""Test independent PS1 observations of a new ZTF orbit without recentering."""
from daily_ps1 import *
from astropy.time import Time
from scipy.spatial import cKDTree
dest=Path('measurements')
name='2019 BX15'
def get():
    w=root/name.replace(' ','_')
    t=[]
    for p in sorted(w.glob('ps1-*.csv.gz')):
        day=int(p.stem.split('-')[-1].split('.')[0])
        d=pd.read_csv(p)
        d=d[d.obsTime.astype(int)==day]
        if len(d):t.append(d)
    return pd.concat(t,ignore_index=True).drop_duplicates('detectID').sort_values('obsTime').reset_index(drop=True)
def filter_visits(d,g):
    t,ix=np.unique(d.obsTime,return_inverse=True)
    rd,c,_=g.predict(as_utc(t),'F51')
    p=vec(*rd.T)
    xy=AS*np.einsum('nij,nj->ni',basis(p)[:,:2][ix],vec(d.ra,d.dec)-p[ix])
    a=d.assign(miss=norm(xy),sig=np.sqrt(np.linalg.eigvalsh(c)[:,1])[ix])
    a['utc']=as_utc(a.obsTime.to_numpy())
    a['z']=np.sqrt(np.einsum('ni,nij,nj->n',xy,np.linalg.inv(c+np.eye(2)*.18**2)[ix],xy))
    a['mag']=-2.5*np.log10(a.psfFlux.where(a.psfFlux>0)/3631.)
    a['V']=a.mag+a.filterID.map({1:-.44,2:.31,3:.58,4:.72,5:.76})
    a['use']=(a.miss<3.5)&(a.z<4.)&a.V.between(20.9,23.3)&(a.psfQfPerfect>.80)&(a.psfFlux/a.psfFluxErr>4.5)
    return a
def fit(b,z,choices):
    q=choices[['utc','ra','dec','mag']].rename(columns={'utc':'mjd'}).assign(code='F51')
    a=pd.concat([b,q],ignore_index=True)
    f=Fit(a.mjd,a.code,a.ra,a.dec,np.where(a.code=='I41',.4,.17),epoch=z.epoch,limits=(54500.,61600.)).solve(z[cols].to_numpy(float))
    return f
def run():
    w,b,z,g=base(name)
    a=filter_visits(get(),g)
    print('days',a.obsTime.astype(int).nunique(),'observations',a.obsTime.nunique(),len(a))
    print(a.nsmallest(10,'z')[['obsTime','filterID','V','z','miss','sig','use']].round(4).to_string(index=False))
    s=a[a.use].sort_values('z').drop_duplicates('obsTime').sort_values('obsTime')
    if not len(s):return
    f=fit(b,z,s)
    print('combined',len(s),round(f.rms,4),norm(f.res)[len(b):].round(3))
    for day in s.obsTime.astype(int).unique():
        part=s[s.obsTime.astype(int)==day]
        u=fit(b,z,s[s.obsTime.astype(int)!=day])
        err=filter_visits(part,u)
        print(day,len(part),'omitted',err.miss.round(3).tolist(),err.z.round(2).tolist(),flush=True)
    a.to_csv(w/'screen.csv.gz',index=False)
if __name__=='__main__':run()
