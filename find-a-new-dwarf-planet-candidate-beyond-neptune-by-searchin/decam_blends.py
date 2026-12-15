"""Recover previously excluded sources on the June 2013 bulge track."""
from decam_strip import *
from itertools import combinations
def groups(d,ex):
    sets=[]
    for r in d.itertuples():
        q=ex[(abs(ex.mjd-r.mjd)<r.deltamjd+.00002)&(AS*norm(vec(ex.ra,ex.dec)-vec(r.ra,r.dec))<1.22*3600)]
        if r.ndet>4 or len(q)>30:continue
        for u in combinations(q.itertuples(),r.ndet):
            t=np.array([z.mjd for z in u])
            if abs(t.mean()-r.mjd)>5.e-6 or abs(np.ptp(t)-r.deltamjd)>5.e-6:continue
            if len({z._asdict()['filter'] for z in u})!=1:continue
            sets.append(dict(id=r.id,exposures=' '.join(str(z.expnum) for z in u),mid=r.mjd+np.mean([z.exptime for z in u])/172800.,
                 band=u[0]._asdict()['filter']))
    return pd.DataFrame(sets)
def freeze():
    q=get(sql(*list(boxes())[1]))
    ex=all_visits()
    ex=ex[ex.mjd.astype(int).isin([56454,56455])]
    q.to_csv(saved/'broader.csv',index=False)
    ex.to_csv(saved/'times.csv',index=False)
def verify():
    a=pd.read_csv(saved/'broader.csv')
    ex=pd.read_csv(saved/'times.csv')
    d=pd.read_csv(saved/'points.csv')
    x=groups(a,ex)
    print('catalog',len(a),'reconstructed',len(x),'distinct',x.id.nunique(),flush=True)
    u=a.merge(x[~x.id.duplicated(keep=False)],on='id')
    u=u[(~u.id.isin(d.id))&(u.band=='r')].copy()
    st,e,_=cloud(d,.25,13)
    t=u.mid.to_numpy()
    pos=predict(st,tdb(t)-e,observer(t,'W84'))[0]
    gap=AS*norm(pos-vec(u.ra,u.dec))
    u['miss']=np.median(gap,axis=0)
    u['worst']=np.max(gap,axis=0)
    y=u[u.worst<.32].copy()
    print('new',len(y),'represented measurements',sum(y.ndet),flush=True)
    print(y[['id','exposures','mid','ndet','rmag','rerr','flags','miss','worst']].round(5).to_string(index=False))
    ids=list(map(int,' '.join(y.exposures).split()))
    assert len(set(ids))==len(ids) and not set(ids).intersection(d.expnum)
    p=pd.concat([d,y.assign(V=y.rmag+.3,mjd=y.mid)],ignore_index=True).sort_values('mjd')
    z=arc(p)
    s,l,rms,lo,hi=z.grid(1700,31)
    print('positions',len(p),'interval',24*np.ptp(p.mjd),'r median',p.V.median()-.3,'RMS and range',rms,lo,hi)
    return p
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    verify()
