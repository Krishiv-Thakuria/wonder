"""Build short motion measurements from separate NSC objects in a common night."""
from four_mosaic import pointings,collect
from reflex_anu import frame,dest,tables
from north_fields import all_visits
from survey_api import ROOT
from sky import AS,vec,norm,unit,basis,observer,lonlat,SYSTEM
from scipy.spatial import cKDTree
import numpy as np,pandas as pd,argparse,json,time
area=ROOT/'motion'
def pairs(x):
    d=x[(x.ndet==1)&x.V.between(16,24.8)].sort_values('mjd').reset_index(drop=True)
    if len(d)<2:return
    t=d.mjd.to_numpy()
    v=vec(d.ra,d.dec)
    dt,ix=np.unique(t,return_inverse=True)
    o=observer(dt,'W84')
    m=d.V.to_numpy()
    result=[]
    counts=np.zeros(6,dtype=int)
    counts[0]=len(d)
    for _,g in d.groupby(t.astype(int)):
        ids=g.index.to_numpy()
        width=np.ptp(t[ids])*24
        if width<.09:continue
        # Join only positions whose angular separation can be covered
        # by a bound body at or outside Neptune in the time available.
        for first in range(0,len(ids),3200):
            a=ids[first:first+3200]
            p=cKDTree(v[a]).sparse_distance_matrix(cKDTree(v[ids]),(min(6,width)*7.2+.45)/AS,output_type='coo_matrix')
            i,j=a[p.row],ids[p.col]
            h=(t[j]-t[i])*24
            keep=(h>.09)&(h<6.)
            counts[1]+=keep.sum()
            keep&=(p.data*AS<7.2*h+.45)&(p.data*AS>.43)&(np.abs(m[i]-m[j])<1.12)
            i,j,h=i[keep],j[keep],h[keep]
            counts[2]+=len(i)
            if not len(i):continue
            mean=unit(v[i]+v[j])
            B=basis(mean)[:,:2,:]
            def tangent(u):return AS*np.einsum('nij,nj->ni',B,u)
            delta=tangent(v[j]-v[i])
            disp=tangent(o[ix[i]]-o[ix[j]])
            inv=np.sum(delta*disp,axis=1)/np.maximum(.01,np.sum(disp*disp,axis=1))
            mag=.5*(m[i]+m[j])
            # The upper distance search includes both prograde and retrograde solutions.
            best=np.full(len(i),np.inf)
            dist=np.zeros(len(i))
            for r in np.geomspace(27.,700.,98):
                loss=norm(delta-disp/r)-np.sqrt(2*SYSTEM/r)/r*AS*h/24
                ok=(loss<best)&(mag-10*np.log10(r)<7.45)
                best[ok]=loss[ok]
                dist[ok]=r
            keep=best<.44
            counts[3]+=sum(keep)
            if not np.any(keep):continue
            ra,dec=lonlat(mean)
            q=pd.DataFrame(dict(id1=d.id.to_numpy()[i],id2=d.id.to_numpy()[j],ra=ra,dec=dec,
               t1=t[i],t2=t[j],ra1=d.ra.to_numpy()[i],dec1=d.dec.to_numpy()[i],ra2=d.ra.to_numpy()[j],dec2=d.dec.to_numpy()[j],
               exp1=d.expnum.to_numpy()[i],exp2=d.expnum.to_numpy()[j],m1=m[i],m2=m[j],V=mag,
               field=d.field.to_numpy()[i],mjd=.5*(t[i]+t[j]),vx=delta[:,0]/h,vy=delta[:,1]/h,rms=0.,
               lever=h/np.sqrt(2.),S=norm(delta)/.21,speed=norm(delta)/h,ref=norm(disp)/h,
               loss=best,best=dist,slope=inv))
            counts[4]+=sum(keep&(norm(delta)>.72))
            counts[5]+=sum(keep&(norm(delta)>.72)&(norm(disp)/h>120))
            result.append(q[keep])
    return (pd.concat(result,ignore_index=True) if result else pd.DataFrame()),counts
def run(last=14):
    area.mkdir(exist_ok=True)
    ex=all_visits()
    allfields=list(pointings())
    for k in range(last):
        if k!=7 and (dest/f'{k:02d}.json').exists():allfields.append((f'anu-{k:02d}',None,k))
    for key,p,r in allfields:
        if (ROOT/'halt').exists() or (area/'stop').exists():return
        flag=area/(key+'.json')
        if flag.exists():continue
        if sum(f.stat().st_size for f in area.glob('*.gz'))>100e6:break
        d=collect([(key,p,r)],ex) if p else frame(r,ex).assign(field=key)
        if len(d)<2:continue
        out=pairs(d)
        if out is None:continue
        q,n=out
        if len(q):q.to_csv(area/(key+'.csv.gz'),index=False)
        print(key,n.tolist(),flush=True)
        flag.write_text(json.dumps(dict(field=key,counts=n.tolist())))
def combined():
    files=[f for f in sorted(area.glob('*-*.csv.gz')) if not f.name.startswith('anu-') or int(f.name[4:6]) in set(range(14))-{7}]
    q=pd.concat([pd.read_csv(a) for a in files],ignore_index=True)
    a=q.drop_duplicates(['id1','id2']).sort_values('mjd').reset_index(drop=True)
    a['id']=a.index.astype(str)
    a['night']=a.mjd.astype(int)
    return a
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--last',type=int,default=14)
    run(p.parse_args().last)
    a=combined()
    print('groups',len(a),'dates',a.night.nunique(),'strong',sum(a.S>4))
