"""Connect newer DELVE singletons with older NSC detections outside their cone."""
from four_mosaic import *
from delve_wide import reader,plans,ready,survey
from pathlib import Path

store=survey/'across'
def gather(i,ex,tiles,cap=10700):
    ra,dec,r=list(plans())[i]
    other=vec(*np.array([t[:2] for label,p,t in tiles]).T)
    dist=AS*norm(other-vec(ra,dec))/3600
    close=[tiles[j] for j in np.argsort(dist) if dist[j]<4.8][:4]
    d=reader(i)
    # Never let two reductions of one exposure appear as different nights.
    # A hard time boundary also isolates the new DELVE coverage.
    d=d[d.mjd>58804].copy()
    if not close or d.mjd.nunique()==0:return
    q=collect(close,ex)
    q=q[q.mjd<58804]
    mask=(q['flags']==0)&(q.bsemi>.60*q.asemi)&(q.fwhm/q.seeing).between(.65,1.55)&(q.err<.153)&q.V.between(16.,23.35)
    q=q.assign(score=q.V+9*q.err+2*abs(q.fwhm/q.seeing-1.)+1.7*(1-q.bsemi/q.asemi)-1.25*(q.ndet==2),ok=mask)
    d=d.assign(field='new',ok=((d['flags']<=2)&(d.b_image>.48*d.a_image)&(d.magerr_psf<.19)&d.V.between(16.,23.5)),
                 score=d.V+8*d.magerr_psf+1.7*(1-d.b_image/d.a_image)+.36*d.extended_class.clip(0,3),ndet=1)
    cs=['id','ra','dec','V','expnum','mjd','filter','field','score','ok','ndet']
    allrows=pd.concat([q[cs],d[cs]],ignore_index=True).sort_values(['mjd','id']).reset_index(drop=True)
    x=isolated(allrows[allrows.ok].copy())
    x['year']=seasons(x.mjd,ra)
    x['rank']=x.groupby(['field','year']).score.rank(method='first')
    new=x[x.field=='new'].nsmallest(3400,'rank')
    old=x[x.field!='new'].nsmallest(cap-len(new),'rank')
    first=pd.concat([old,new]).sort_values(['mjd','id']).reset_index(drop=True)
    return (ra,dec,6.4),allrows,first,[t[0] for t in close]
def one(i,w,ex,tiles,lib,cat):
    pack=gather(i,ex,tiles)
    if not pack:return dict(tile=i)
    field,b,s,near=pack
    center=field[:2]
    later=(s.field=='new').to_numpy()
    stats=dict(tile=i,near=near,n=len(b),initial=len(s),new=int(sum(later)),nights=s[later].mjd.astype(int).nunique(),
           counts=[],mixed=0,refined=0,predictions=0,hits=[0]*9,results=0)
    print('search',i,len(b),len(s),stats['new'],stats['nights'],near,flush=True)
    if not sum(later):return stats
    z,counters=trial(lib[0],s,center,w/'temp.part',gap=65.,span=3110.,minimum=.85,projection=coordinates)
    stats['counts']=counters.tolist()
    if not len(z):return stats
    ix=z[keys].to_numpy()
    mask=np.any(later[ix],axis=1)&~np.all(later[ix],axis=1)&(np.ptp(s.V.to_numpy()[ix],axis=1)<1.27)
    z=z[mask].reset_index(drop=True)
    stats['mixed']=len(z)
    if not len(z):return stats
    a=fitall(s,z,center,station=site,minimum=34.)
    stats['refined']=len(a)
    if not len(a):return stats
    a['ids']=[' '.join(u) for u in s.id.to_numpy()[a[keys].values]]
    h,n=match(lib[1],b,a,field,w,window=3360.,station=site,seeds=s)
    stats['predictions']=int(n[1])
    if len(h):
        v=np.median(s.V.to_numpy()[a[keys].values],axis=1)
        h['dv']=abs(b.V.values[h.member]-v[h.trial])
        h=h[(h.dv<.97)&(h.sep<1.2)].copy()
        stats['hits']=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
        h.to_csv(w/'hits.csv',index=False)
        if stats['hits'][0]:
            ids=h.trial[h.control==0].unique()
            v=a.iloc[ids]
            v.to_csv(w/'test.csv',index_label='trial')
            sample=b[b.id.isin(set(' '.join(v.ids).split())|set(h.id[h.control==0]))].copy()
            sample.to_csv(w/'positions.csv',index=False)
            r=inspect(a,sample,h,cat,site=site)
            if len(r):
                stats['results']=len(r)
                r.to_csv(w/'orbits.csv',index=False)
    return stats
def run(minutes):
    deadline=time.monotonic()+minutes*60.
    ex=all_visits()
    lib=(nearer(store),predict(store))
    tiles=list(pointings())
    cat=Catalog()
    while True:
        for i,f in enumerate(plans()):
            if (ROOT/'halt').exists() or (store/'stop').exists():return
            w=store/f'{i:03d}'
            name=w/'stats.json'
            if name.exists() or not ready(i):continue
            w.mkdir(exist_ok=True)
            s=one(i,w,ex,tiles,lib,cat)
            name.write_text(json.dumps(s,default=int))
            print('done',s,flush=True)
        if time.monotonic()>deadline:break
        time.sleep(45)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    run(p.parse_args().minutes)
