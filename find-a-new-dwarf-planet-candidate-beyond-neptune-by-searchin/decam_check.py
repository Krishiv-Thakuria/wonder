"""Independent observing windows for the southern three-pair fit."""
from decam_gravity import *
from reflex_plan import forecast,bands
from legacy import request as cutout,frames,score
from sky import DATA
def load(j):
    a=pd.read_csv(out/'seeds.csv.gz').loc[j]
    d=pd.read_csv(out/'measurements.csv',dtype={'source':str,'code':str})
    u=d[d.uid.isin(list(map(int,a.ids.split())))].copy()
    return u,solve(u,a,Gravity(48500.,62000.))
def plan(j):
    u,f=load(j)
    q=forecast(u,f,dm.all_visits())
    print('fit',j,elements(f.state),'rms',f.rms,flush=True)
    print('windows',len(q),'nights',q.mid.astype(int).nunique(),flush=True)
    q.to_csv(out/f'plan-{j}.csv',index=False)
    z=q[(q.sep<.995)&(q.gap>1.)].groupby(q.mid.astype(int)).head(1)
    print(z[['mid','expnum','filter','margin','sigma','sep','ra0','dec0']].head(9).round(4).to_string(index=False))
def observe(j,exp):
    q=pd.read_csv(out/f'plan-{j}.csv')
    y=next(q[q.expnum==exp].itertuples())
    key=f'dm-{j}-{exp}'
    path=cutout(key,y.ra0,y.dec0,size=96)
    vals=[]
    for t in frames(path):
        a=score(t,[y.ra0,y.dec0])
        if a:
            v=y.depth95+bands[y.filter]-y.margin
            val=10**(.4*(a['cal']-v+bands[a['band']]))/a['err']
            vals.append(dict(expected=val,**a))
    x=pd.DataFrame(vals)
    if len(x):
        print('fields',len(x),'median',np.median(x.sn),'target',x[x.exp==exp][['exp','sn','expected']])
        x.to_csv(out/(key+'.csv'),index=False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('trial',type=int)
    p.add_argument('--exp',type=int)
    z=p.parse_args()
    if z.exp:observe(z.trial,z.exp)
    else:plan(z.trial)
def original(j,exp):
    import north_independent as ni
    w=out/str(j)
    w.mkdir(exist_ok=True)
    q=pd.read_csv(out/f'plan-{j}.csv')
    r=next(q[q.expnum==exp].itertuples())
    ni.w=w
    ni.image(r)
