"""Restore original measurements, refit and check every date of the retained trails."""
from rubin_forecast import *
from rubin_drift import centered,assess
from rubin_opjoin import solve,to_obs,offset
from known import Catalog,intersections

targets=[(38,328),(75,44),(81,4),(81,6),(68,4)]
def candidate(w,n,k):
    p=pd.read_csv(w/f'{n}-fits.csv').set_index('case').loc[k]
    a=pd.read_csv(w/f'{n}-used.csv.gz')
    q=a[a.case==k].copy()
    other=w/f'{n}-extra.csv.gz'
    if other.exists():
        b=pd.read_csv(other)
        z=b[(b.case==k)&(b.miss<.85)]
        q=pd.concat([q,z],ignore_index=True)
    q=q.sort_values('utc').drop_duplicates('visit').reset_index(drop=True)
    return q,p

def evaluate(q,p):
    f=solve(to_obs(q),p[cols].to_numpy(float),p.epoch)
    e=elements(f.state)
    H=q.V.median()-10*np.log10(e['r'])
    print('fit',len(q),'r',round(e['r'],3),'a',round(e['a'],2),'inc',round(e['inc'],2),'H',round(H,3),
           'rms',round(f.rms,3),'max',round(max(norm(f.res)),3),flush=True)
    q=q.copy()
    q['resid']=norm(f.res)
    for day,x in q.groupby(q.utc.astype(int)):
        try:
            h=solve(to_obs(q.drop(x.index)),f.state,f.epoch)
            z=offset(h,x)
            q.loc[x.index,'hold']=z.err
            q.loc[x.index,'sig']=z.sigma
        except (ValueError,np.linalg.LinAlgError):pass
    print('max leave-night-out',q.hold.max(),flush=True)
    if len(q)<20:
        print(q[['measurement_id','utc','ra','dec','V','band','resid','hold','sig','reliability']].round(4).to_string(index=False),flush=True)
    else:print(q.groupby(q.utc.astype(int)).agg(n=('visit','size'),miss=('hold','max'),worst=('resid','max')).round(3),flush=True)
    return f,q

def augment(q,x,f):
    near=[]
    for day,y in q.groupby(q.utc.astype(int)):
        a=x[abs(x.utc-day-.5)<.5]
        v=vec(a.ra,a.dec)
        t=cKDTree(vec(y.ra,y.dec))
        b=a[t.query(v)[0]*AS<55].copy()
        if not len(b):continue
        b=offset(f,b)
        near.append(b)
        u=b[(abs(b.V-y.V.median())<1.15)&(b.err<40)]
        print('date',day,'sources',len(u),'near',sum(u.err<1.15),'oids',u.oid.nunique(),flush=True)
        if len(u)>1 and len(u)<35:
            print('motion',np.round(assess(u),4))
            print(u[['oid','utc','east','north','V','err','reliability']].head(9).round(4).to_string(index=False))
    return pd.concat(near,ignore_index=True)

def check(n,k,x,w,cat):
    print('target',n,k,flush=True)
    q,p=candidate(w,n,k)
    g,t=evaluate(q,p)
    for r in q.groupby(q.utc.astype(int)).head(1).itertuples():
        print(int(r.utc),cat.near(r.utc,'X05',r.ra,r.dec,1)[0])
    b=augment(q,x,g)
    b.to_csv(w/f'check-{n}-{k}.csv.gz',index=False)
    t.to_csv(w/f'checked-{n}-{k}.csv',index=False)

if __name__=='__main__':
    w=area/'optimized1'
    x=data()
    cat=Catalog()
    for n,k in targets:
        if (ROOT/'halt').exists():break
        check(n,k,x,w,cat)
