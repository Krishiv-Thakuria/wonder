"""Pick the deepest distinct nights along each proposed orbit and obtain cutouts."""
from ztf_frames import *
from pan_tess import detection
from sky import AS,vec,norm
from tess_path import geocentric
from sky import tdb,earth,observer,lonlat
import argparse


def track(k,t):
    if k==5:
        u=tdb(t)
        rho=geocentric('Sedna',u)+earth(u)-observer(t,'I41')
        return np.column_stack(lonlat(rho)),np.zeros((len(t),2,2))
    g=detection(k,False)
    return g.predict(t,'I41')[:2]


def choose(k):
    if k==5:a=meta(57.,7.68,58390,58555,2.4)
    else:a=meta(60.15,27.1,58390,58555,2.52)
    a=a[(a.filtercode.isin(['zr','zg']))&(a.maglimit>19.8)&(a.seeing<3.0)&(a.imgtypecode=='o')].copy()
    a['mjd']=a.obsjd-2400000.5+a.exptime/172800.
    t,idx=np.unique(a.mjd,return_inverse=True)
    rd,c=track(k,t)
    a['lon'],a['lat']=rd[idx].T
    a['sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])[idx]
    a['c00'],a['c01'],a['c11']=c[idx,0,0],c[idx,0,1],c[idx,1,1]
    inside=np.ones(len(a),bool)
    u=vec(a.lon,a.lat)
    v=vec(a.ra,a.dec)
    corners=[vec(a[f'ra{i}'],a[f'dec{i}']) for i in range(1,5)]
    for x,y in zip(corners,corners[1:]+corners[:1]):
        z=np.cross(x,y)
        z=z/norm(z)[:,None]
        inside&=(np.sum(z*u,axis=1)*np.sign(np.sum(z*v,axis=1))>70/AS)
    b=a[inside].copy()
    b['date']=b.mjd.astype(int)
    b['priority']=b.maglimit-.15*b.seeing-.74*(b.filtercode=='zg')-.05*b.sigma
    b=b.sort_values(['priority','pid'],ascending=False).drop_duplicates('date')
    print('case',k,'eligible',len(a),'covered',sum(inside),'different dates',len(b),flush=True)
    return b


def collect(k,limit):
    plan=folder/f'case{k}.csv'
    if not plan.exists():choose(k).to_csv(plan,index=False)
    a=pd.read_csv(plan)
    for r in a.head(limit).itertuples():
        if (ROOT/'halt').exists() or (folder/'stop').exists():return
        raw=cut(r,r.lon,r.lat)
        with fits.open(io.BytesIO(raw)) as hd:
            h=hd[0].header
            x,y=WCS(h,naxis=2).all_world2pix([[r.lon,r.lat]],0)[0]
            print(k,r.Index,r.pid,r.mjd,r.filtercode,hd[0].data.shape,round(x,1),round(y,1),h.get('MAGZP'),h.get('SEEING'),len(raw),flush=True)
            if r.Index==0:print('header',[(i,h[i]) for i in ('MAGZP','MAGZPRMS','FWHM','SEEING','MAGLIM','OBSJD','EXPTIME','GAIN','BUNIT','FILTER') if i in h],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('cases',nargs='+',type=int)
    p.add_argument('--limit',type=int,default=1)
    a=p.parse_args()
    for k in a.cases:collect(k,a.limit)
