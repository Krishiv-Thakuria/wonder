"""Compare the remaining middle-season positions against DR10 source models."""
from sky_middleprior import *
from decam_angularmodels import retrieve,proximity,score
from sky_drift import stop
import time
def inputs():
    d,c,ids=sample()
    g=pd.read_csv(dest/'asteroids.csv',dtype={'id':str,'label':str,'code':str}).rename(columns={'arcsec':'gap'})
    v=missing(d,c,g)
    s=pd.read_csv(dest/'seeds.csv.gz').set_index('id')
    names=list(dict.fromkeys(' '.join(v.sort_values('row').ids).split()))
    q=s.loc[names].reset_index().sort_values(['code','ra'])
    return v,q

def audit(q,t):
    z=proximity(q,t)
    if len(t):
        from sky import AS,norm,vec
        dist=AS*norm(vec(q.ra,q.dec)[:,None]-vec(t.ra,t.dec))
        k=t.iloc[dist.argmin(axis=1)]
        z['bands']=np.sum(k[['nobs_'+f for f in 'griz']].to_numpy()>0,axis=1)
    else:z['bands']=0
    return z
def run(live=False):
    v,q=inputs()
    p=folder/'static';p.mkdir(exist_ok=True)
    print('links',len(v),'seeds',len(q),q.code.value_counts().to_dict(),flush=True)
    frames=[]
    for k in range(0,len(q),62):
        if stop():return
        f=p/f'catalog-{k}.csv'
        fresh=not f.exists()
        if fresh and not live:break
        d=retrieve(q.iloc[k:k+62],f)
        frames.append(d)
        print(k,len(d),flush=True)
        if fresh and k+62<len(q):time.sleep(94)
    if frames:
        t=pd.concat(frames,ignore_index=True).drop_duplicates(['brickname','objid'])
        full=62*len(frames)>=len(q)
        if full:t.to_csv(dest/'background.csv.gz',index=False)
        a=q.iloc[:62*len(frames)]
        r=audit(a,t)
        r.to_csv(p/'coincidences.csv',index=False)
        b=score(v,r)
        if len(b):b.to_csv(p/'ranked.csv',index=False)
        return r,b
def replay():
    v,q=inputs()
    t=pd.read_csv(dest/'background.csv.gz')
    r=audit(q,t)
    b=score(v,r)
    z=r[r.code=='I41']
    print('ZTF groups near persistent models',sum(z.coincidence),'of',len(z))
    print('specific case',r[r.id=='ZTF22aapzhte'][['id','sep','type','bands5','g','r','i','z']].round(3).to_string(index=False))
    print('clean fits',sum(b.coincidence==0),'also min separation',sum(b.minsep>.7))
    return r,b
if __name__=='__main__':
    import sys
    if '--retrieve' in sys.argv:run(True)
    replay()
