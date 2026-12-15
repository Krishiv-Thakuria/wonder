"""Propagate the COSMOS paths into observations outside the seed dates."""
from rubin_blind import *
from rubin_link import SYSTEM,negative
from sky import lonlat


def admissible(p,u):
    a=arc(u)
    a.sig[:]=.145
    z=np.geomspace(.96*p.lo,1.04*p.hi,175)
    vz=np.linspace(-1.,1.,31)[:,None]*np.sqrt(2*SYSTEM/z)
    s,chi,res=a.profile(z,vz)
    best=np.asarray([getattr(p,c) for c in cols])
    use=negative(s)&(chi<p.rms**2*len(u)/.145**2+9)
    s=s[use]
    idx=np.unique(np.linspace(0,len(s)-1,min(len(s),400)).astype(int))
    return np.vstack([best,s[idx]])


def coverage(p,u,d,cache):
    st=admissible(p,u)
    t,o,v,which=cache
    obs,inv=np.unique(which,return_inverse=True)
    sky=predict(st[:1],t[obs]-p.epoch,o[obs])[0][0]
    delta=AS*norm(v-sky[inv])
    result=[]
    for day,y in d.groupby(d.utc.astype(int)):
        if day in u.utc.astype(int).values:continue
        ids=y.index.to_numpy()
        j=ids[delta[ids].argmin()]
        mid=np.array([d.utc.iloc[j]])
        pts=predict(st,tdb(mid)-p.epoch,observer(mid,'X05'))[0][:,0]
        radius=max(AS*norm(pts-pts[0]))
        # Exact comparison at each alert time wherever the envelope is close.
        idx=ids[delta[ids]<radius*1.25+6.]
        best=np.inf
        nearest=''
        for k in idx:
            uu=predict(st,t[which[k]:which[k]+1]-p.epoch,o[which[k]:which[k]+1])[0][:,0]
            distance=np.min(AS*norm(uu-v[k]))
            if distance<best:best=distance;nearest=str(d.measurement_id.iloc[k])
        local=ids[delta[ids]<220.]
        r=dict(tile=p.tile,case=p.case,day=day,around=len(local),visits=d.visit.iloc[local].nunique(),nominal=delta[j],
            envelope=radius,near=best,nearest=nearest,grid=len(st),closest=str(d.measurement_id.iloc[j]))
        result.append(r)
    z=pd.DataFrame(result)
    print('path',p.tile,p.case,'r',round(p.r,2),'H',round(p.H,2),'grid',len(st),'dates with >=5 nearby',sum(z.around>=5),
          'nominal',round(z.nominal.min(),3),'envelope best',round(z.near.min(),3),'within 1.5',sum(z.near<1.5),flush=True)
    return z


def packet():
    f,t,trails,m=read('cosmos')
    d=pd.concat([raw(i) for i in range(14,23)],ignore_index=True).drop_duplicates('measurement_id').reset_index(drop=True)
    d=d[d.ra.notna()&d.dec.notna()&(~d.isnegative)&(~d.isdipole)].reset_index(drop=True)
    print('independent pool',len(d),'dates',d.utc.astype(int).nunique(),'visits',d.visit.nunique(),flush=True)
    cache=geometry(d)
    outrows=[]
    short=[]
    total=[]
    seen=set()
    for p in t[(t.fast==0)&(t.fixed==0)&(t.sep>10)].itertuples():
        if len(trails[(trails.tile==p.tile)&(trails.case==p.case)]):continue
        if p.ids in seen:continue
        seen.add(p.ids)
        w=stream/f'{p.tile:03d}'
        a=pd.read_csv(w/'motions.csv')
        v=a[a.case==p.case].copy().assign(tile=p.tile)
        r=pd.read_csv(w/'trails.csv')
        y=r[r.case==p.case].copy()
        total.append(v)
        for k in y.itertuples():
            shared=len(set(k.trail.split())&set(p.ids.split()))
            if shared>=2:short.append(dict(tile=p.tile,case=p.case,day=k.day,ids=k.trail,shared=shared))
        target=m.loc[list(map(int,p.ids.split()))]
        outrows.append(coverage(p,target,d,cache))
    q=pd.concat(outrows,ignore_index=True)
    g=pd.DataFrame(short)
    a=pd.concat(total,ignore_index=True)
    ids=set(' '.join(g.ids).split())|set(q.closest)|set(q.nearest)
    d[d.measurement_id.astype(str).isin(ids)|d.oid.isin(a.oid)].to_csv(out/'cosmos-extra.csv',index=False)
    q.to_csv(out/'cosmos-coverage.csv',index=False)
    g.to_csv(out/'cosmos-short.csv',index=False)
    a.to_csv(out/'cosmos-motion.csv',index=False)


def review():
    f,t,l,m=read('cosmos')
    z=pd.read_csv(out/'cosmos-coverage.csv')
    x=pd.read_csv(out/'cosmos-extra.csv')
    d=x.set_index('measurement_id',drop=False)
    s=pd.read_csv(out/'cosmos-short.csv')
    for r in s.itertuples():
        v=d.loc[list(map(int,r.ids.split()))]
        speed,length,rms=slopes(v)
        print('short',r.tile,r.case,r.day,len(v),'shared',r.shared,'speed',round(speed,2),
              'travel',round(length,3),'RMS',round(rms,3))
    for (i,k),y in z.groupby(['tile','case']):
        p=t[(t.tile==i)&(t.case==k)].iloc[0]
        u=m.loc[list(map(int,p.ids.split()))]
        st=admissible(p,u)
        v=d.loc[y.closest.astype('int64')]
        a=predict(st[:1],tdb(v.utc.values)-p.epoch,observer(v.utc.values,'X05'))[0][0]
        err=AS*norm(a-vec(v.ra,v.dec))
        np.testing.assert_allclose(err,y.nominal,atol=.001)
        print('coverage',i,k,len(st),sum(y.around>=5),'closest',round(min(err),3),'within 1.5',sum(y.near<1.5))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    a=p.parse_args()
    if a.freeze:packet()
    review()
