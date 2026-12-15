"""Blind search inputs from single Sloan scans. Reject persistent sources locally."""
from stripe_api import folder,query,time,np,pd,requests,ROOT
from scipy.spatial import cKDTree
from astropy.time import Time
from sky import vec,AS,norm
import argparse,json


def table(ra,dec,radius):
    return query(f'''select top 49000 p.objID,p.run,p.ra,p.dec,p.type,p.psfMag_g as g,
    p.psfMag_r as r,p.psfMag_i as i,p.psfMagErr_r as err,p.rowv,p.colv,p.rowc,f.mjd_r,f.quality
    from dbo.fGetNearbyObjAllEq({ra:.7f},{dec:.7f},{radius*60:.5f}) n
    join PhotoObjAll p on n.objID=p.objID join Field f on p.fieldID=f.fieldID
    where p.psfMag_r between 13 and 23 and p.psfMagErr_r<0.32 and p.type in (3,6)
    and p.run not in (106,206)''')


def select(d):
    assert len(d)<49000
    x=d.dropna(subset=['mjd_r','rowc','ra','dec']).copy().reset_index(drop=True)
    t=x.mjd_r.to_numpy()+3.0471e-7*x.rowc.to_numpy()
    x['mjd']=Time(t,format='mjd',scale='tai').utc.mjd
    x['V']=x.r+.30
    x['id']='S'+x.objID.astype(str)
    pairs=cKDTree(vec(x.ra,x.dec)).query_pairs(1.15/AS,output_type='ndarray')
    fixed=np.unique(pairs[abs(t[pairs[:,0]]-t[pairs[:,1]])>.65])
    x=x.drop(index=fixed)
    x=x[(x.type==6)&(x.err<.23)&x.r.between(15,22.55)&(x.quality>0)].copy()
    x['v']=np.hypot(x.rowv,x.colv)*150.
    return x.sort_values(['mjd','ra','id']).reset_index(drop=True)


def test(ra,dec,r):
    d=table(ra,dec,r)
    print('sample',ra,dec,r,len(d),d.run.nunique(),d.mjd_r.min(),d.mjd_r.max(),flush=True)
    if len(d)>=49000:return
    x=select(d)
    print('unique',len(x),'slow',sum(x.v<8),'visits',x.run.nunique(),'dates',x.mjd.astype(int).nunique(),flush=True)
    print(x[['ra','dec','g','r','i','err','v','mjd']].head(4).round(3).to_string(index=False),flush=True)
    print(x.groupby('run').size().nlargest(6).to_dict(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ra',type=float,nargs='?',default=0.2)
    p.add_argument('dec',type=float,nargs='?',default=0.0)
    p.add_argument('radius',type=float,nargs='?',default=.125)
    a=p.parse_args()
    test(a.ra,a.dec,a.radius)
