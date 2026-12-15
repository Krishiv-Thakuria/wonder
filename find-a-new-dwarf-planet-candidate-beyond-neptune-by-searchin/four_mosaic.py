"""Join adjacent NSC footprints before generating the orbit seeds."""
from four_cross import *
from north_search import paired,isolated,nearer,trial,fitall
from survey_match import coordinates
from ztf_extra import offsets
mosaic=base/'mosaic'
def combinations():
    cone=list(pointings())
    pos=vec(*np.array([u[:2] for k,p,u in cone]).T)
    used=set()
    # Greedy groups around an unassigned pointing. Allow two previous
    # neighbors in adjacent groups to reduce the effect of seams.
    while True:
        options=[]
        for j in range(len(cone)):
            if j in used:continue
            dist=AS*norm(pos-pos[j])/3600
            order=np.argsort(dist)
            unseen=[h for h in order if h not in used and dist[h]<3.25][:6]
            if len(unseen)<2:continue
            old=[h for h in order if h in used and dist[h]<2.65][:2]
            options.append((-len(unseen),-len(old),sum(dist[unseen]),j,unseen,old))
        if not options:return
        _,_,_,j,x,y=min(options)
        used.update(x)
        yield cone[j][2][:2],[cone[h] for h in x+y]
def collect(group,ex):
    rows=[]
    for tag,p,r in group:
        b=pd.read_csv(p)
        d=(sample(b,ex) if 'gmag' in b.columns else prepare(b[b.ndet==1],ex,wide=True)).dropna(subset=['V'])
        col=['id','ra','dec','V','expnum','mjd','ndet','seeing','filter','err','flags','fwhm','asemi','bsemi']
        rows.append(d[col].assign(field=tag))
    return pd.concat(rows,ignore_index=True).drop_duplicates('id').sort_values(['mjd','id']).reset_index(drop=True)
def choose(q,cap,center):
    x=q[(q['flags']==0)&q.V.between(16.,22.95)&(q.err<.156)&(q.bsemi>.61*q.asemi)&(q.fwhm/q.seeing).between(.69,1.49)].copy()
    x=isolated(x)
    x['score']=x.V+10*x.err+1.7*(1-x.bsemi/x.asemi)+2*abs(x.fwhm/x.seeing-1.)-1.1*(x.ndet==2)
    x['year']=seasons(x.mjd,center[0])
    x['rank']=x.groupby(['field','year']).score.rank(method='first')
    return x.nsmallest(cap,'rank').sort_values(['mjd','id']).reset_index(drop=True)
def process(i,center,group,ex,lib,cat,cap,folder):
    w=folder/f'{i:03d}'
    w.mkdir(exist_ok=True)
    start=time.monotonic()
    q=collect(group,ex)
    d=choose(q,cap,center)
    print('start',i,center,len(q),len(d),d.field.value_counts().to_dict(),flush=True)
    stats=dict(i=i,tiles=[a for a,p,r in group],n=len(q),initial=len(d),pairs=int(sum(d.ndet==2)),predictions=0,hits=[0]*9,results=0)
    z,n=trial(lib[0],d,center,w/'temp.part',gap=54.,span=2300.,minimum=1.,projection=coordinates)
    stats.update(counts=n.tolist(),quartets=len(z))
    if len(z):
        idx=z[keys].values
        mixed=np.any(d.field.to_numpy()[idx]!=d.field.to_numpy()[idx[:,0],None],axis=1)
        ok=np.ptp(d.V.to_numpy()[idx],axis=1)<1.21
        z=z[mixed&ok].reset_index(drop=True)
    a=fitall(d,z,center,station=site,minimum=34.) if len(z) else z
    stats.update(retained=len(z),refined=len(a))
    print('mixed',i,len(z),len(a),flush=True)
    if not len(a):return stats
    a['ids']=[' '.join(row) for row in d.id.to_numpy()[a[keys].values]]
    h,c=match(lib[1],q,a,(*center,5.),w,window=2600.,station=site,seeds=d)
    stats['predictions']=int(c[1])
    if len(h):
        h=h[h.sep<1.1].copy()
        v=np.median(d.V.to_numpy()[a[keys].values],axis=1)
        h['dv']=abs(q.V.values[h.member]-v[h.trial])
        h=h[h.dv<.86].copy()
        stats['hits']=h.groupby('control').size().reindex(range(9),fill_value=0).tolist()
        if len(h):h.to_csv(w/'hits.csv',index=False)
        if stats['hits'][0]:
            trials=np.unique(h.trial[h.control==0])
            ids=set(' '.join(a.ids.iloc[trials]).split())|set(h.id[h.control==0])
            d0=q[q.id.isin(ids)].copy()
            a.iloc[trials].to_csv(w/'seeds.csv',index_label='trial')
            d0.to_csv(w/'positions.csv',index=False)
            r=inspect(a,d0,h,cat,site=site)
            if len(r):
                stats['results']=len(r)
                r.to_csv(w/'orbits.csv',index=False)
    stats['seconds']=round(time.monotonic()-start,2)
    return stats
def main(cap,start,stop):
    folder=mosaic/str(cap)
    fn=nearer(folder),predict(folder)
    cat=Catalog()
    ex=all_visits()
    for i,(center,group) in enumerate(combinations()):
        if not start<=i<stop:continue
        if (ROOT/'halt').exists() or (mosaic/'stop').exists():return
        flag=folder/f'{i:03d}'/'stats.json'
        if flag.exists():continue
        try:
            s=process(i,center,group,ex,fn,cat,cap,folder)
            flag.write_text(json.dumps(s,default=int))
            print('done',s,flush=True)
        except RuntimeError as e:print(i,'limit',str(e)[:110],flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--cap',type=int,default=8950)
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=60)
    arg=p.parse_args()
    main(arg.cap,arg.start,arg.stop)
