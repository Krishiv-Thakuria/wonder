"""Find a moving pair on each of just two nights, including split object IDs."""
import argparse,time,json
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from rubin_brighter import load,area,targets,ROOT
from rubin_dec_link import prepare,solve,at,Catalog,cols,AS,norm,elements
from ztf_tracks import coords
from rubin_stream import centers,raw
from rubin_dec_sky import fields as decfields,getone,wide
from sky import vec,dot
out=area.parent/'double'
def pairs(t,h,b,V):
    i,j=cKDTree(h).query_pairs(28.,output_type='ndarray').T
    dt=t[j]-t[i]
    v=norm(h[j]-h[i])
    ok=(dt>.006)&(dt<.21)&(v>.155)&(v<6.8*24*dt+.24)&(abs(V[i]-V[j])<.85)
    i,j=i[ok],j[ok]
    # A bound orbit must also be able to reproduce the direction of motion.
    best=np.full(len(i),1e5)
    for g in 1./np.geomspace(26,600,32):
        err=norm((h[j]-h[i])+g*(b[j]-b[i]))-AS*.0245*g**1.5*(t[j]-t[i])
        best=np.minimum(best,err)
    return np.stack([i[best<.28],j[best<.28]],axis=1)
def link(d,center):
    p=coords(d.assign(mjd=d.utc),center,station='X05')
    t,h,V=p[:,0],p[:,1:3],p[:,6]
    b=p[:,3:5]-h*p[:,5:6]
    tracks=pairs(t,h,b,V)
    counts=[len(tracks),0,0,0]
    seeds=[]
    for n,edge in enumerate(tracks[:-1]):
        other=tracks[n+1:]
        dt=t[other[:,0]]-t[edge[0]]
        x=h[other[:,0]]-h[edge[0]]
        rows=(dt>.62)&(dt<151.)&(norm(x)<173.*dt+2.)&(abs(V[other[:,0]]-V[edge[0]])<.88)
        counts[1]+=int(rows.sum())
        if not rows.any():continue
        ids=np.c_[np.tile(edge,(rows.sum(),1)),other[rows]]
        w=t[ids]-t[ids[:,0],None]
        f=(w[:,1:3]/w[:,3:4])[:,:,None]
        def diff(val):
            r=val[ids]-val[ids[:,0],None]
            return r[:,1:3]-r[:,3:4]*f
        x,y=diff(h),diff(b)
        # The pair centroids determine the mean velocity. For each inverse
        # distance test both internal displacements against that velocity.
        base=h[ids[:,3]]-h[ids[:,0]]
        par=b[ids[:,3]]-b[ids[:,0]]
        score=np.full(len(ids),1.e8)
        dist=np.zeros(len(ids))
        for r in np.geomspace(26.,590.,104):
            speed=norm(base+par/r)/w[:,3]
            err=np.sqrt(np.sum((x+y/r)**2,axis=(1,2)))
            value=np.where(speed<AS*.0255/r**1.5+.23/w[:,3]+.08,err,1.e8)
            win=value<score
            dist[win]=r
            score[win]=value[win]
        keep=score<.315
        counts[2]+=int(sum(keep))
        for ix in np.where(keep)[0]:
            if np.ptp(V[ids[ix]])<1.04:seeds.append((score[ix],dist[ix],tuple(ids[ix])))
    counts[3]=len(seeds)
    return sorted(seeds),counts
def process(i,kind):
    dest=out/f'{kind}-{i:03d}'
    dest.mkdir(exist_ok=True,parents=True)
    if (dest/'done.json').exists():return
    reader,centers0={'bright':(load,targets),'sky':(raw,centers),'late':(getone,decfields)}[kind]
    a=reader(i)
    x=prepare(a).reset_index(drop=True) if len(a) else a
    info=dict(tile=i,raw=len(a),n=len(x),counts=[0]*4,results=0)
    if len(x)>=4:
        seeds,info['counts']=link(x,list(centers0())[i][:2])
        print('pairs',kind,i,len(x),info['counts'],flush=True)
        paths=[]
        visits=[]
        seen=set()
        cat=Catalog() if len(seeds) else None
        for score,r,k in seeds:
            if (ROOT/'halt').exists() or (out/'stop').exists():return
            u=x.iloc[list(k)]
            try:
                g=solve(u,r)
                e=elements(g.state)
                if g.rms>.14 or e['r']<27.5 or e['a']<0 or e['q']<7.:continue
                z=at(g,a)
                d=z[(z.dist<.54)&(abs(z.V-u.V.median())<1.2)].sort_values('dist').drop_duplicates('visit').sort_values('utc')
                key=tuple(sorted(d.measurement_id))
                if key in seen or not set(u.measurement_id)<=set(key):continue
                f=solve(d,e['r'])
                ef=elements(f.state)
                if ef['a']<=0 or ef['q']<7. or f.rms>.17:continue
            except (ValueError,np.linalg.LinAlgError):continue
            seen.add(key)
            row=d.iloc[len(d)//2]
            label,gap=cat.near(row.utc,'X05',row.ra,row.dec,1)[0]
            case=len(paths)
            h=d.V.median()-10*np.log10(ef['r'])
            days=d.utc.astype(int).nunique()
            paths.append(dict(tile=i,case=case,score=score,r0=r,n=len(d),days=days,V=d.V.median(),H=h,
                        epoch=f.epoch,rms=f.rms,near=label,gap=gap,**ef,**dict(zip(cols,f.state))))
            visits.append(d.assign(case=case,tile=i,seed=d.measurement_id.isin(u.measurement_id),residual=norm(f.res)))
            print('double',kind,i,case,len(d),days,round(ef['r'],2),round(h,2),label,gap,flush=True)
        if paths:
            pd.DataFrame(paths).to_csv(dest/'fits.csv',index=False)
            pd.concat(visits).to_csv(dest/'visits.csv.gz',index=False)
            info['results']=len(paths)
    (dest/'done.json').write_text(json.dumps(info,default=int))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('kind',choices=['bright','sky','late'])
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=90)
    ar=p.parse_args()
    for i in range(ar.start,ar.stop):
        if (ROOT/'halt').exists() or (out/'stop').exists():break
        if ar.kind=='bright' and not (area/f'{i:03d}.json').exists():continue
        if ar.kind=='late' and not (wide/f'{i:03d}.json').exists():continue
        process(i,ar.kind)
