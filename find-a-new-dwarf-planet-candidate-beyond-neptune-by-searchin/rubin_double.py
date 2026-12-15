"""Join separate earlier-night fits of the weak December motion. Check all other dates."""
from rubin_recover import *
from rubin_opjoin import to_obs,solve,offset
from itertools import combinations

def pairs():
    z=dataset()
    h=pd.read_csv(area/'oldalert-orbits.csv')
    pool=pd.read_csv(area/'oldalert-others.csv').drop_duplicates('measurement_id')
    b=pool.groupby('oid').utc.agg(['size','mean'])
    accepted=[]
    for i,j in combinations(b.index,2):
        if abs(b.loc[i,'mean']-b.loc[j,'mean'])<1:continue
        a=pool[pool.oid==i]
        c=pool[pool.oid==j]
        v=h[h.measurement.isin(a.measurement_id)]
        if not len(v):continue
        start=v.iloc[0]
        for flag,x in [('all',z),('first',z[z.utc<61383])]:
            d=pd.concat([a,c,x],ignore_index=True)
            try:f=solve(to_obs(d),start[cols].to_numpy(float),start.epoch)
            except Exception as e:print(str(e)[:90]);continue
            e=elements(f.state)
            print(i,j,flag,'rms',round(f.rms,3),'max',round(max(norm(f.res)),3),'r',round(e['r'],2),'a',round(e['a'],2),
                'q',round(e['q'],2),'inc',round(e['inc'],2),'extra miss',round(offset(f,z.iloc[-1:]).err.iloc[0],3),flush=True)
            if f.rms>.24 or e['a']<=0:continue
            result=offset(f,z)
            print(result.groupby(result.utc.astype(int)).err.agg(['mean','max']),flush=True)
            tag='joint'+str(len(accepted))
            d.to_csv(area/f'{tag}-src.csv',index=False)
            accepted.append(dict(ids=f'{i} {j}',n=len(d),rms=f.rms,maxerr=max(norm(f.res)),tag=tag,flag=flag,
                epoch=f.epoch,**e,**dict(zip(cols,f.state))))
    if accepted:pd.DataFrame(accepted).to_csv(area/'double.csv',index=False)

def inspect():
    d=pd.read_csv(area/'oldalert-others.csv').drop_duplicates('measurement_id')
    cat=Catalog()
    for k,g in d.groupby('oid'):
        a=g.iloc[0]
        print(k,len(g),g.V.median(),g.band.tolist(),cat.near(a.utc,'X05',a.ra,a.dec,1),flush=True)

if __name__=='__main__':
    inspect()
    pairs()
