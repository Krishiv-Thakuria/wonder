"""Test which single archival measurements predict additional independent nights."""
from rubin_dig import *
from sky import elements,dtype

def baseline(label):
    for i,k in groups+known:
        old,d,b=load(i,k,'',False)
        if b['name']!=label:continue
        x=to_obs(old)
        y=to_obs(d)
        u=solve(x,b[cols].values.astype(float),b.epoch)
        f=solve(np.r_[x,y[y['mjd'].astype(int)==int(y['mjd'].min())]],u.state,b.epoch)
        return np.r_[x,y],solve(np.r_[x,y],f.state,b.epoch)
    if label in ['field37','field38','field73']:
        i=int(label[5:])
        name=f'band-{i}' if i==73 else f'winter-{i}'
        d=pd.read_csv(saved/f'{name}-positions.csv')
        b=pd.read_csv(saved/f'{name}-fit.csv').iloc[0]
        x=to_obs(d)
        return x,solve(x,b[cols].values.astype(float),b.epoch)
    raise ValueError(label)

def cached(name):
    plan=pd.read_csv(home/'plan.csv')
    data=[]
    n=0
    for sql,x in requests_for(plan[plan.name==name]):
        n+=1
        p=home/(hashlib.sha256(sql.encode()).hexdigest()[:17]+'.csv.gz')
        if p.exists():
            data.append(extract(x,pd.read_csv(p)))
    print(name,len(data),'of',n,'queries available',flush=True)
    return pd.concat(data,ignore_index=True).sort_values('mid') if data else pd.DataFrame()

def ground(a):
    m=np.zeros(len(a),dtype=dtype)
    m['mjd']=a.mid
    m['code']=b'W84'
    for k in ['ra','dec']:m[k]=a[k]
    return m

def error(g,a):
    xy,c,_=g.predict(a.mid.to_numpy(float),'W84')
    return norm(vec(*xy.T)-vec(a.ra.to_numpy(float),a.dec.to_numpy(float)))*AS

def predict(name,a):
    b=a[(a.distance<4.8)&(abs(a['diff'])<1.45)&(a['flags']<=3)].copy()
    print('rows',len(a),'candidates',len(b),flush=True)
    if not len(b):return
    x,g=baseline(name)
    print('prior',len(x),'rms',g.rms,'span',np.ptp(x['mjd']),flush=True)
    paths=set()
    best=[]
    for j,r in b.iterrows():
        try:
            y=solve(np.r_[x,ground(b.loc[[j]])],g.state,g.epoch)
        except (ValueError,np.linalg.LinAlgError):continue
        if norm(y.res[-1])>.55:continue
        z=b.copy()
        z['miss']=error(y,z)
        use=z[z.miss<.7].sort_values('miss').drop_duplicates('expnum')
        if use.mid.astype(int).nunique()<2:continue
        group=tuple(sorted(use.index))
        if group in paths:continue
        paths.add(group)
        fit=solve(np.r_[x,ground(use)],y.state,y.epoch)
        use=use.copy()
        use['resid']=error(fit,use)
        for day,d in use.groupby(use.mid.astype(int)):
            u=use[use.mid.astype(int)!=day]
            f=solve(np.r_[x,ground(u)],fit.state,fit.epoch)
            use.loc[d.index,'held']=error(f,d)
        best.append((use.mid.astype(int).nunique(),len(use),use.held.max(),j,fit,use))
    order=sorted(best,key=lambda z:(-z[0],-z[1],z[2]))
    print('combinations',len(order),flush=True)
    for nights,n,worst,j,g,z in order[:3]:
        print('seed',b.loc[j,'expnum'],'nights',nights,'measurements',n,'rms',round(g.rms,3),'max held',round(worst,3),'r',round(elements(g.state)['r'],4),flush=True)
        print(z[['expnum','mid','filter','mag_auto','magerr_auto','flags','objectid','east','north','miss','resid','held']].sort_values('mid').round(3).head(14).to_string(index=False),flush=True)
    return order

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('names',nargs='*',default=['2025 NB192'])
    args=p.parse_args()
    for name in args.names:
        a=cached(name)
        if len(a):predict(name,a)
