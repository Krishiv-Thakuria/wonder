"""Search three distinct DECaPS seasons and predict unused dates in DECaPS and NSC."""
from decaps_strip import strip,centers
from four_mosaic import collect,combinations,nearer,predict,trial,fitall,match,keys,coordinates,site,inspect,Catalog,all_visits,isolated,ROOT
from ztf_sparse import seasons
import argparse,json,time
import pandas as pd,numpy as np
center=(257.977,-29.144)
def data(n):
    chunks=[]
    for p in sorted(strip.glob('???.csv.gz')):
        if int(p.name[:3])>=n:continue
        a=pd.read_csv(p)
        a['tile']=int(p.name[:3])
        chunks.append(a)
    d=pd.concat(chunks,ignore_index=True).drop_duplicates('obj_id')
    good=(abs(d.dt)<.2)&(d.sep<1.25)&(d['filter']==d.band)
    q=d[good].copy()
    q['mjd']=q.start+q.exptime/172800.
    q['year']=seasons(q.mjd,center[0])
    q['field']='DECaPS'
    q['err']=1.086/q.snr_avg
    print('DECaPS',len(d),len(q),q.expnum.nunique(),'nights',q.start.astype(int).nunique(),flush=True)
    return q.sort_values(['mjd','id']).reset_index(drop=True)
def seeds(q,cap):
    x=isolated(q[(q.snr_avg>=6.5)&(q.fracflux_avg>.45)&(q.rchi2_avg<2.5)&(q.qf_avg>.94)&q.V.between(16,23.2)].copy())
    x['score']=x.V+7*x.err+2.8*(1-x.fracflux_avg)+abs(np.log(x.rchi2_avg))
    x['rank']=x.groupby(['tile','year']).score.rank(method='first')
    return x.nsmallest(cap,'rank').sort_values(['mjd','id']).reset_index(drop=True)
def run(n,cap,external=True,multiple=False):
    tag='groups' if multiple else 'run'
    w=strip/f'{tag}-{n:02d}-{cap}'
    w.mkdir(parents=True,exist_ok=True)
    q=data(n)
    if multiple:
        from decaps_plus import augment
        q,d=augment(q,n,cap)
    else:d=seeds(q,cap)
    stats=dict(cones=n,cap=cap,timed=len(q),visits=q.expnum.nunique(),initial=len(d),refined=0,tests=0,hits=[0]*9,results=0)
    lib=nearer(w),predict(w)
    edge,c=trial(lib[0],d,center,w/'part.tmp',gap=97.,span=1100.,minimum=.76,projection=coordinates)
    stats.update(counts=c.tolist(),edges=len(edge))
    if len(edge):
        keep=np.ptp(d.V.values[edge[keys].values],axis=1)<1.15
        if multiple:keep&=np.any((d.field=='multi').values[edge[keys].values],axis=1)
        edge=edge[keep].copy().reset_index(drop=True)
    a=fitall(d,edge,center,station=site,minimum=34.) if len(edge) else edge
    print('fits',len(d),c.tolist(),len(edge),len(a),flush=True)
    stats.update(refined=len(a),colors=len(edge))
    if len(a):
        a['ids']=[' '.join(x) for x in d.id.to_numpy()[a[keys].values]]
        if external:
            t=list(combinations())[5][1]
            u=collect(t,all_visits())
            q=pd.concat([q,u],ignore_index=True).sort_values(['mjd','id']).reset_index(drop=True)
            stats['external']=len(u)
        a.to_csv(w/'seeds.csv.gz',index=False)
        h,k=match(lib[1],q,a,(*center,6.5),w,window=2850.,station=site,seeds=d)
        stats['tests']=int(k[1])
        if len(h):
            h=h[h.sep<1.05].copy()
            h['dv']=abs(q.V.values[h.member]-np.median(d.V.values[a[keys].values[h.trial]],axis=1))
            h=h[h.dv<.91].copy()
            h['field']=q.field.to_numpy()[h.member]
            h['delta']=np.min(abs(d.mjd.values[a[keys].values[h.trial]]-q.mjd.values[h.member,None]),axis=1)
            h=h[h.delta>.6].copy()
            stats['hits']=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
            h.to_csv(w/'hits.csv',index=False)
            if stats['hits'][0]:
                if multiple:
                    # Restrict expensive full fits to the measured seed and match IDs.
                    active=h[h.control==0]
                    ids=set(' '.join(a.ids.iloc[active.trial]).split())|set(active.id)
                    pool=q[q.id.isin(ids)].copy()
                    pool.to_csv(w/'tested.csv',index=False)
                else:pool=q
                r=inspect(a,pool,h,Catalog(),site=site)
                if len(r):
                    r.to_csv(w/'orbits.csv',index=False)
                    q[q.id.isin(' '.join(r.ids).split())].to_csv(w/'positions.csv',index=False)
                    stats['results']=len(r)
    (w/'stats.json').write_text(json.dumps(stats,default=int))
    print(stats,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('--cap',type=int,default=13500)
    p.add_argument('--local',action='store_true')
    p.add_argument('--groups',action='store_true')
    args=p.parse_args()
    if not (ROOT/'halt').exists():run(args.n,args.cap,not args.local,args.groups)
