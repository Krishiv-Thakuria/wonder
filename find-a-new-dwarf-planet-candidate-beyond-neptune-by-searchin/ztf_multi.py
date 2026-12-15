"""Retrieve individual alerts within each ZTF short group and estimate its velocity."""
from ztf_oppositions import *
from ztf_catalog import fetch,cols,path as cache
from sky import AS,norm,vec,basis
import requests
work=root/'multi'
def sql(i):
    ra,dec,r=grid()[i]
    return (f"SELECT {cols} FROM ztf.object AS o JOIN ztf.detection AS d ON d.oid=o.oid "
            "WHERE o.ndet>=2 AND o.deltajd BETWEEN 0.012 AND 0.4 AND "
            f"1=CONTAINS(POINT('ICRS',o.meanra,o.meandec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{r:.7f}))")
def alerts(i):
    a=fetch(sql(i))
    return a.sort_values(['oid','mjd','candid']).drop_duplicates(['oid','candid']).reset_index(drop=True)
def measure(i):
    a=alerts(i)
    z=data(i)
    a=a[a.oid.isin(z.id)].copy()
    a['V']=a.magpsf+a.fid.map({1:-.43,2:.32,3:.55})
    b=a.groupby('oid').agg(mjd=('mjd','mean'),ra=('ra','mean'),dec=('dec','mean'),V=('V','median'),
        lo=('V','min'),hi=('V','max'),n=('candid','size'),pos=('isdiffpos','min'),drb=('drb','max'),
        rb=('rb','max'),near=('distnr','min'),err=('sigmapsf','median')).reset_index()
    ix=b.set_index('oid').index.get_indexer(a.oid)
    t=(a.mjd.to_numpy()-b.mjd.to_numpy()[ix])*24.
    v=vec(b.ra,b.dec)
    xy=AS*np.einsum('nij,nj->ni',basis(v)[:,:2][ix],vec(a.ra,a.dec)-v[ix])
    def total(v):return np.bincount(ix,weights=v,minlength=len(b))
    den=total(t*t)
    vel=np.column_stack([total(t*x) for x in xy.T])/np.maximum(den[:,None],1.e-10)
    b['lever']=np.sqrt(den)
    b['rms']=np.sqrt(total(norm(xy-vel[ix]*t[:,None])**2)/b.n)
    b['vx'],b['vy']=vel.T
    b['speed']=norm(vel)
    b['travel']=b.speed*b.lever
    b['width']=b.hi-b.lo
    b['id']=b.oid
    b['year']=seasons(b.mjd,grid()[i][0])
    return b.sort_values('mjd').reset_index(drop=True),a
def select(x):
    return x[(x.width<1.13)&(x.pos==1)&(x.rms<.33)&x.V.between(14.9,22.35)&
             (x.lever>.18)&(x.speed<6.2+.65/x.lever)&(x.near.isna()|(x.near>1.8)|(x.near<0))&
             ((x.drb>.60)|(x.rb>.45))].copy().reset_index(drop=True)
def retrieve(begin,end):
    work.mkdir(exist_ok=True)
    errors=0
    for i in range(begin,min(end,len(grid()))):
        if (root/'stop').exists() or (work/'stop').exists() or (ROOT/'halt').exists():return
        if sum(p.stat().st_size for p in root.rglob('*') if p.is_file())>590e6:return
        w=work/f'{i:03d}.json'
        if w.exists() or not (dest/f'{i:03d}'/'stats.json').exists():continue
        try:
            t=time.monotonic()
            print('asking',i,grid()[i],flush=True)
            live=not cache(sql(i)).exists()
            b,y=measure(i)
            d=select(b)
            z=dict(tile=i,rows=len(y),groups=len(b),unique=y.candid.nunique(),selected=len(d),seconds=round(time.monotonic()-t,2))
            w.write_text(json.dumps(z,default=int))
            print(z,flush=True)
            errors=0
            if live:time.sleep(74)
        except (ValueError,requests.RequestException) as e:
            print('issue',type(e).__name__,str(e)[:128],flush=True)
            errors+=1
            if errors>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
            time.sleep(85+errors*65)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=132)
    a=p.parse_args()
    retrieve(a.start,a.stop)
