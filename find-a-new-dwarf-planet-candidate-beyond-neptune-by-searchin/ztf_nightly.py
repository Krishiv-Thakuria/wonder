"""Coadd alert coordinates at the level of one night before linking orbits."""
import argparse,json,time
from pathlib import Path
import numpy as np,pandas as pd,requests
from scipy.spatial import cKDTree
from ztf_sample import get,path,root
from ztf_tracks import build,match,groups
from ztf_review import test,identify
from ztf_pluto import separation
from ztf_fit import fit,predict
from ztf_sweep import controls
from sky import AS,vec,norm
from known import Catalog

dest=root/'nightly'


def query(ra,dec,r):
    return ('SELECT oid,firstmjd,deltajd,meanra,meandec,ndet,diffpos,stellar FROM ztf.object '
            'WHERE ndet>=2 AND deltajd BETWEEN 0.012 AND 0.4 AND '
            f"1=CONTAINS(POINT('ICRS',meanra,meandec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{r:.7f}))")


def positions(x):
    # Use the midpoint as an approximation. Revisit individual alert
    # times and centroid measurements for any proposed orbit.
    d=x[x.diffpos!=False].copy()
    d['mjd']=d.firstmjd+.5*d.deltajd
    d=d.rename(columns={'meanra':'ra','meandec':'dec','oid':'id'})
    d=d.dropna(subset=['mjd','ra','dec']).sort_values(['mjd','ra','id']).reset_index(drop=True)
    assert d.id.is_unique
    d['V']=20.
    xy=vec(d.ra,d.dec)
    ij=cKDTree(xy).query_pairs(1.5/AS,output_type='ndarray')
    dt=abs(d.mjd.values[ij[:,0]]-d.mjd.values[ij[:,1]])
    return d.drop(index=np.unique(ij[dt>1.])).reset_index(drop=True)


def grid():
    # Keep a larger radius than in the sparse singleton survey.
    out=[(ra,dec,5.5) for ra,dec,r in controls]
    for h in [0.,9.,-9.,18.,-18.,27.,-27.]:
        for j in range(36):
            k=(1 if j%2==0 else -1)*((j+1)//2)
            ra=(90.+10*k+5*(int(abs(h)/9)%2))%360
            dec=round(float(np.rad2deg(np.arctan(np.sin(np.deg2rad(ra))*np.tan(np.deg2rad(23.439))))+h),5)
            if dec>=-29.:out.append((ra,dec,5.5))
    return out


def one(i,field,f,cat):
    start=time.monotonic()
    w=dest/f'{i:03d}'
    w.mkdir(exist_ok=True,parents=True)
    raw=get(query(*field))
    d=positions(raw)
    if len(d)>30000:raise ValueError('too many rows')
    a,q,n=match(f,d,field[:2],105.,w)
    g=groups(q,a)
    print('tile',i,field,'raw',len(raw),'kept',len(d),'sets',n[-1],'groups',len(g),flush=True)
    v=a.iloc[q.member].reset_index(drop=True)
    v['group']=q.group
    v['support']=q.support
    v['r0']=1./q.g
    records=[]
    for k,d0 in v.groupby('group'):
        for j,x in enumerate([d0,d0[d0.support>=2]]):
            if j and (len(x)==len(d0) or x.mjd.astype(int).nunique()<4):continue
            rec=dict(tile=i,group=k,core=bool(j),n=len(x),span=np.ptp(x.mjd),ids=' '.join(x.id))
            try:
                # A massless-particle fit is singular at the position
                # of one of the bodies already exerting gravity.
                delta=separation(x)
                if np.max(delta)<1.:
                    rec.update(nearest='Pluto system',catalog=np.median(delta),catmax=max(delta),inside=len(x))
                else:
                    rec.update(identify(cat,x))
                    rec.update(test(x,a))
            except (ValueError,OverflowError,np.linalg.LinAlgError) as e:rec.update(error=str(e)[:90])
            print('fit',i,k,j,len(x),rec.get('nearest'),round(rec.get('catalog',9999),3),
                  round(rec.get('rms',9999),3),round(rec.get('r',0.),2),rec.get('additional'),flush=True)
            records.append(rec)
    v.to_csv(w/'members.csv',index=False)
    g.to_csv(w/'groups.csv',index=False)
    (w/'tests.json').write_text(json.dumps(records,default=lambda x:x.item()))
    stats=dict(tile=i,ra=field[0],dec=field[1],radius=field[2],raw=len(raw),kept=len(a),
               sets=n.tolist(),groups=len(g))
    tmp=w/'stats.tmp'
    tmp.write_text(json.dumps(stats))
    tmp.replace(w/'stats.json')
    print('done',i,round(time.monotonic()-start,2),flush=True)


def run(start,stop,delay):
    cat=Catalog()
    f=build(dest)
    last=0.
    failed=0
    for i,field in enumerate(grid()):
        if not start<=i<stop or (dest/f'{i:03d}'/'stats.json').exists():continue
        if (root/'stop').exists() or (dest/'stop').exists():return
        if sum(p.stat().st_size for p in root.rglob('*') if p.is_file())>600e6:return
        live=not path(query(*field)).exists()
        if live:time.sleep(max(0,last+delay-time.monotonic()))
        if (root/'stop').exists() or (dest/'stop').exists():return
        try:
            one(i,field,f,cat)
            failed=0
        except (ValueError,requests.RequestException,RuntimeError) as err:
            print('failed',i,str(err)[:130],flush=True)
            if isinstance(err,requests.HTTPError) and err.response.status_code in [401,403,429]:return
            failed+=1
            if failed>=3:return
        if live:last=time.monotonic()+60*failed


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=6)
    p.add_argument('--delay',type=float,default=56.)
    a=p.parse_args()
    run(a.start,a.stop,max(45.,a.delay))
