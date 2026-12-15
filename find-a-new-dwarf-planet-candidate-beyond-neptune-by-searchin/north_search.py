"""Reconstruct DECam timing for pairs and single detections, then profile orbits."""
import argparse,json,time
import pandas as pd,numpy as np
from north_fields import base,all_visits,vec,norm,AS
from north_rank import fields,ROOT
from survey_match import prepare,coordinates
from south_edge import keys,match,predictor,follow
from ztf_tracks import build as quartet,match as window,groups
from ztf_sparse import trial,fitall
from pan_closer import build as nearer

out=base/'links'
offsets={'g':-.43,'r':.30,'i':.54,'z':.68,'VR':.1}


def identify(x,exp,t):
    u=exp.mjd.to_numpy()
    j=np.clip(np.searchsorted(u,t),1,len(u)-1)
    j-=abs(t-u[j-1])<abs(t-u[j])
    e=exp.iloc[j].reset_index(drop=True)
    good=(abs(t-u[j])<.000008)&(AS*norm(vec(e.ra,e.dec)-vec(x.ra,x.dec))<1.22*3600)
    return e,good


def paired(raw,exp):
    # For two measurements the mean start and baseline recover both starts.
    # Require an exact timing and pointing match at BOTH ends.
    w=raw[(raw.ndet==2)&raw.deltamjd.between(.00035,.105)].copy()
    x=prepare(w,wide=True).reset_index(drop=True)
    a,ok=identify(x,exp,x.start.to_numpy()-.5*x.deltamjd.to_numpy())
    b,good=identify(x,exp,x.start.to_numpy()+.5*x.deltamjd.to_numpy())
    x['expnum']=a.expnum
    x['second']=b.expnum
    x['filter']=a['filter']
    x['filter2']=b['filter']
    x['mjd']=(a.mjd+b.mjd)/2+(a.exptime+b.exptime)/345600.
    x['seeing']=(a.fwhm+b.fwhm)/2
    m=x[['gmag','rmag','imag','zmag','vrmag']].to_numpy()
    mag=np.where((m>=15)&(m<25.5),m+np.array(list(offsets.values())),np.nan)
    x['V']=pd.DataFrame(mag).median(axis=1)
    mask=ok&good&(a.expnum!=b.expnum)&(x.fwhm/x.seeing).between(.43,1.95)
    return x[mask].copy()


def sample(raw,ex):
    p=paired(raw,ex)
    d=prepare(raw[raw.ndet==1],ex,wide=True)
    q=pd.concat([d,p],ignore_index=True).dropna(subset=['V']).sort_values(['mjd','ra','id']).reset_index(drop=True)
    return q


def select(q):
    q=q[(q['flags']==0)&(q.bsemi>.60*q.asemi)&(q.fwhm/q.seeing).between(.64,1.55)&
             (q.err<.155)&(q.V<23.2)].copy()
    if len(q)>14000:
        # Keep all eligible pairs first. Order singles by photometric quality,
        # seeing consistency and brightness. Keep a bounded pilot in dense sky.
        q['priority']=q.V+8*q.err+2*abs(q.fwhm/q.seeing-1.)-5*(q.ndet==2)
        q=q.nsmallest(14000,'priority').sort_index()
    return q


def isolated(q):
    from scipy.spatial import cKDTree
    # Only the seeds have tight photometry cuts. For the additional
    # predictions keep all isolated measurements, including fainter ones.
    x=vec(q.ra,q.dec)
    i,j=cKDTree(x).query_pairs(.60/AS,output_type='ndarray').T
    other=abs(q.mjd.values[i]-q.mjd.values[j])>.42
    remove=np.zeros(len(q),bool)
    remove[i[other]]=True
    remove[j[other]]=True
    return q[~remove].reset_index(drop=True)


def one(r,exp,lib,dense=False):
    t=time.monotonic()
    w=out/f'{r.tile:03d}'
    w.mkdir(exist_ok=True,parents=True)
    center=r.ra,r.dec
    field=r.ra,r.dec,r.radius
    raw=pd.read_csv(base/f'{r.tile:03d}.csv.gz')
    q=sample(raw,exp)
    if dense:q=isolated(q)
    d=select(q)
    if dense:
        quality=d.V+13*d.err+4*abs(d.fwhm/d.seeing-1.)+2*(1-d.bsemi/d.asemi)-4*(d.ndet==2)
        d=d.assign(rank0=quality).nsmallest(3400,'rank0').sort_index()
    print('start',r.tile,'raw',len(raw),'wide',len(q),'two',sum(q.ndet==2),'chosen',len(d),sum(d.ndet==2),flush=True)
    if not len(d):raise ValueError('empty')
    stats=dict(tile=r.tile,raw=len(raw),wide=len(q),pairs=int(sum(q.ndet==2)),selected=len(d),
               paired=int(sum(d.ndet==2)),refined=0,trials=0,passes=0,hits=[0]*9)
    v,a,n=window(lib[0],d,center,130,w,'W84')
    g=groups(a,v)
    stats.update(window=n.tolist(),groups=len(g))
    g.to_csv(w/'groups.csv',index=False)
    if len(g):
        z=v.iloc[a.member].reset_index(drop=True)
        z['group']=a.group
        z['r0']=1./a.g
        z.to_csv(w/'members.csv',index=False)
        print(g.head(6).round(3).to_string(index=False),flush=True)
    print('quartets',r.tile,n.tolist(),len(g),flush=True)
    z,n=trial(lib[1],d,center,w/'part.tmp',gap=50.,span=2300.,minimum=1.,projection=coordinates)
    if len(z):z=z[np.ptp(d.V.to_numpy()[z[keys].values],axis=1)<1.35].reset_index(drop=True)
    print('edge',r.tile,n.tolist(),len(z),flush=True)
    stats.update(edge=n.tolist(),colors=len(z))
    if len(z):
        a=fitall(d.reset_index(drop=True),z,center,station='W84',minimum=34.)
        stats.update(refined=len(a))
        if len(a):
            a[keys]=d.index.to_numpy()[a[keys].values]
            a['ids']=[' '.join(x) for x in q.id.to_numpy()[a[keys].values]]
            a.to_csv(w/'seeds.csv.gz',index=False)
            b,c=match(lib[2],q,a,field,w,window=2400.,station='W84')
            stats.update(predictions=int(c[1]))
            if len(b):
                follow(q,a,b,w,stats)
                if stats['passes']:
                    ids=' '.join(pd.read_csv(w/'trials.csv').query('hold<1').ids).split()
                    q[q.id.isin(ids)].to_csv(w/'support.csv',index=False)
    tmp=w/'stats.tmp'
    tmp.write_text(json.dumps(stats,default=lambda x:x.item()))
    tmp.replace(w/'stats.json')
    print('done',r.tile,stats['refined'],stats['hits'],stats['passes'],round(time.monotonic()-t,2),flush=True)


def run(minutes,dense,start=0):
    end=time.monotonic()+minutes*60
    lib=quartet(out),nearer(out),predictor(out)
    ex=all_visits()
    table=fields()
    skipped=set()
    while True:
        for r in table.itertuples():
            if r.tile<start:continue
            if dense and r.tile not in (0,1,2,3,5):continue
            if (ROOT/'halt').exists() or (base/'stop').exists():return
            if r.tile in skipped or (out/f'{r.tile:03d}'/'stats.json').exists():continue
            if not (base/f'{r.tile:03d}.csv.gz').exists():continue
            try:one(r,ex,lib,dense)
            except (ValueError,RuntimeError,np.linalg.LinAlgError) as err:
                print('skip',r.tile,str(err)[:140],flush=True)
                skipped.add(r.tile)
        if time.monotonic()>end:return
        time.sleep(45)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0)
    p.add_argument('--dense',action='store_true')
    p.add_argument("--start",type=int,default=0)
    args=p.parse_args()
    if args.dense:out=base/'dense'
    out.mkdir(exist_ok=True,parents=True)
    run(args.minutes,args.dense,args.start)
