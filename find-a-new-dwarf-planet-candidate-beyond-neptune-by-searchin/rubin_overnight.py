"""Recover coherent slow trails across Rubin DIA object boundaries in a single night."""
from rubin_return import *
from sky import SYSTEM,lonlat
from rubin_rate import measure
from known import Catalog

def find(q):
    # Generate same-night motion hypotheses, then restore other exposures.
    v=vec(q.ra,q.dec)
    tr=cKDTree(v)
    t=q.utc.to_numpy()*24.
    m=q.V.to_numpy()
    visit=q.visit.to_numpy()
    ij=tr.query_pairs(16./AS,output_type='ndarray')
    if not len(ij):return []
    i,j=ij.T
    dt=t[j]-t[i]
    ds=AS*norm(v[j]-v[i])
    use=(dt>.10)&(ds>.38)&(ds<7.*dt+.3)&(abs(m[j]-m[i])<1.20)
    i,j=i[use],j[use]
    if not len(i):return []
    e=basis(v)[:,:2]
    t0=np.median(t)/24.
    p=observer(t0+np.array([-.01,.01]),'X05')
    ref=-e@((p[1]-p[0])*AS/.48)
    speed=AS*np.einsum('nij,nj->ni',e[i],v[j]-v[i])/(t[j]-t[i])[:,None]
    inv=np.clip(np.sum(speed*ref[i],axis=1)/norm(ref[i])**2,.002,1/27.)
    filt=norm(speed-ref[i]*inv[:,None])<1.2*np.sqrt(2*SYSTEM)*AS/24*inv**1.5+.42/(t[j]-t[i])+.12
    cand=[]
    seen=set()
    near={}
    for k,a in enumerate(i):
        if not filt[k]:continue
        if a not in near:near[a]=np.asarray(tr.query_ball_point(v[a],17/AS))
        u=near[a]
        if len(u)<3:continue
        times=t[u]-t[a]
        xy=AS*(v[u]-v[a])@e[a].T
        err=norm(xy-times[:,None]*speed[k])
        pre=u[(err<.38)&(abs(m[u]-m[a])<1.15)]
        if len(pre)<3:continue
        key=tuple(sorted(pre))
        if key in seen:continue
        seen.add(key)
        for rad in (.38,.32,.27):
            h=np.argsort(err)
            h=h[(err[h]<rad)&(abs(m[u[h]]-m[a])<1.15)]
            h=h[np.unique(visit[u[h]],return_index=True)[1]]
            if len(h)<3:break
            mat=np.column_stack([np.ones(len(u)),times])
            coeff=np.linalg.lstsq(mat[h],xy[h],rcond=None)[0]
            err=norm(xy-mat@coeff)
        if len(h)<3:continue
        span=np.ptp(times[h])
        rms=np.mean(err[h]**2)**.5
        dist=norm(coeff[1])*span
        if rms>.185 or span<.13 or dist<.42 or norm(coeff[1])>7.:continue
        cand.append((len(h),rms,span,tuple(sorted(u[h]))))
    accepted=[]
    used=set()
    for n,rms,span,idx in sorted(cand,key=lambda z:(-z[0],z[1],-z[2])):
        if len(used.intersection(idx))>1:continue
        accepted.append(q.iloc[list(idx)])
        used.update(idx)
    print('night',int(t[0]/24.),'positions',len(q),'pairs',len(i),'allowed',sum(filt),'trails',len(accepted),flush=True)
    return accepted

def trails(d):
    a=select(d)
    print('raw',len(d),'isolated',len(a),flush=True)
    groups=[]
    for day,q in a.groupby(a.utc.astype(int)):
        if (ROOT/'halt').exists() or (area/'stop').exists():return
        groups.extend(find(q.sort_values('utc')))
    if not groups:return pd.DataFrame(),pd.DataFrame()
    pts=pd.concat([x.assign(dia=x.oid,oid=i+1) for i,x in enumerate(groups)],ignore_index=True)
    pts=pts.drop_duplicates('measurement_id')
    m=measure(pts)
    m['track']=m.name.astype(int)
    m['unique']=m.track.map(pts.groupby('oid').dia.nunique())
    m['ids']=m.track.map(pts.groupby('oid').measurement_id.apply(lambda s:' '.join(s.astype(str))))
    m['likely']=(m.rmin<=m.rmax)&(m.signif>3.)&(m.rms<.17)
    print('trails',len(m),'potential slow',sum(m.likely),flush=True)
    return m,pts

def run(older):
    label='earlier' if older else 'recent'
    d=get(not older)
    m,x=trails(d)
    if not len(m):return
    y=m[m.likely].copy()
    if len(y):
        cat=Catalog()
        y[['near','gap']]=[cat.near(r.mjd,'X05',r.ra,r.dec,1)[0] for r in y.itertuples()]
        print(y.sort_values('signif',ascending=False)[['track','n','unique','mjd','mag','speed','rms','signif','rmin','rmax','near','gap']].head(12).round(3).to_string(index=False),flush=True)
        y.to_csv(area/f'{label}-motion.csv',index=False)
    m.to_csv(area/f'{label}-trails.csv',index=False)
    x.to_csv(area/f'{label}-positions.csv.gz',index=False)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--older',action='store_true')
    run(p.parse_args().older)
