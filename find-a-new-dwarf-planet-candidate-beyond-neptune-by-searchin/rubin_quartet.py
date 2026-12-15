"""Profile pairs of distinct, earlier nights for a December COSMOS trail."""
from rubin_recover import *
from pathlib import Path
from itertools import combinations

def load(freeze,local):
    f=area if local or freeze else saved
    def path(k):return f/f'oldalert-{k}.csv'
    h=pd.read_csv(path('orbits'))
    d=pd.read_csv(path('seeds'))
    assert np.all(d.measurement_id==h.measurement)
    if freeze:
        for k,x in [('orbits',h),('seeds',d)]:x.to_csv(saved/path(k).name,index=False)
    return h,d

def run(freeze=False,local=False):
    h,d=load(freeze,local)
    m=dataset().assign(code='X05')
    x=pd.concat([m,d],ignore_index=True)
    z=x.assign(mjd=x.utc)
    mat,wt=matrices(z)
    fast=Rapid(8.,'decpair')
    s=np.ascontiguousarray(h[cols].to_numpy(float))
    dt=h.t.values
    v=d.V.values
    n=len(m)
    idx=[*range(n),0,0]
    t=h.epoch.iloc[0]
    visits=z.visit.values
    pairs=0
    passed=[]
    best=set()
    print('eligible',len(h),'nights',d.utc.astype(int).nunique(),'min two-body miss',min(h['min']),flush=True)
    for i,j in combinations(range(len(h)),2):
        if abs(dt[i]-dt[j])<.5:continue
        if pairs%5000==0:
            if (ROOT/'halt').exists() or (area/'stop').exists():return
            print('pairs',pairs,'bound',len(passed),flush=True)
        pairs+=1
        idx[-2:]=[n+i,n+j]
        try:
            b,r=fast.fit(s[i],t,mat[idx],len(idx),wt[idx])
            if not (np.max(r)<.58 and np.mean(r*r)<.192**2):continue
            orb=elements(b)
            if not (orb['a']>0 and orb['r']>27. and orb['q']>7.):continue
            sep=norm(fast.evaluate(b,t,mat)[:,:,0])
            extra=np.arange(n,len(x))
            more=extra[(sep[n:]<.66)&(~np.isin(visits[n:],visits[idx]))]
            used=np.r_[idx,more[np.unique(visits[more],return_index=True)[1]]]
            key=tuple(sorted(used))
            if key in best:continue
            best.add(key)
            y,r=fast.fit(b,t,mat[used],len(used),wt[used])
            e=elements(y)
        except (ValueError,np.linalg.LinAlgError):continue
        if not (e['a']>0 and e['r']>27. and e['q']>7. and max(r)<.62 and np.mean(r*r)<.21**2):continue
        use=z.iloc[used]
        passed.append(dict(i=i,j=j,n=len(used),nights=use.utc.astype(int).nunique(),epoch=t,
             rms=np.mean(r*r)**.5,worst=max(r),V=use.V.median(),H=use.V.median()-10*np.log10(e['r']),
             spread=np.ptp(use.V),src=' '.join(str(u-n) for u in used[n:]),**e,**dict(zip(cols,y))))
    print('tried',pairs,'distinct passing',len(passed),flush=True)
    if passed:
        p=pd.DataFrame(passed).sort_values(['nights','n','rms'],ascending=[False,False,True])
        print(p[['src','n','nights','rms','worst','r','a','q','H','spread']].head(15).round(4).to_string(index=False),flush=True)
        if freeze or local:p.to_csv(area/'passing.csv',index=False)
    return passed

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--local',action='store_true')
    a=p.parse_args()
    run(a.freeze,a.local)
