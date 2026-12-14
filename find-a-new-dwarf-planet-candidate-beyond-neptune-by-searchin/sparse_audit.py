"""Veto apparently precise triplets using withheld rows from the same visits."""
import numpy as np,pandas as pd
from sky import AS,DATA,rows,norm,vec,stations,tdb,observer
from tracks import load,group_rows
from fourth import load_seeds
from refit import makefit
from bridge import keys

def audit(tag='sparse'):
    data=rows()
    f,idx=load()
    a,s=load_seeds(tag)
    e=pd.read_csv(DATA/tag/'extra.csv')
    v=pd.read_csv(DATA/tag/'validation.csv')
    out=[]
    for seed in v.query('joint<.30 and a>0 and r>28').sort_values('held').seed:
        state=a.loc[seed]
        indices=state[['i','j','k']].values.astype(int)
        x=group_rows(f,idx,s.orig.values[indices])
        extra=data[e[(e.seed==seed)&(e.gap>140)].row.values]
        initial=np.r_[x,extra]
        orbit=makefit(initial,state.epoch,state[keys].values.astype(float))
        print('checking',seed,'raw',len(initial),'rms',round(orbit.rms,4),flush=True)
        for name in np.unique(initial['name']):
            m=initial[initial['name']==name]
            allobs=data[data['name']==name]
            for code in np.unique(m['code']):
                t=m['mjd'][m['code']==code]
                same=allobs[allobs['code']==code]
                dt=np.min(abs(same['mjd'][:,None]-t),axis=1)
                other=(dt<90)&~np.isin(same['line'],initial['line'])
                if not other.any():continue
                b=same[other]
                pos,_,_=orbit.predict(b['mjd'],b['code'])
                dist=norm(vec(*pos.T)-vec(b['ra'],b['dec']))*AS
                for z,r,h in zip(b,dist,dt[other]):
                    out.append(dict(seed=seed,name=name.decode().strip(),code=code.decode(),mjd=z['mjd'],gap=h,
                                    mag=z['mag'],sep=r))
                print(name,code,len(b),'other rows','nearest in time',round(24*dt[other].min(),4),'h',
                      'separations min/max',np.round([dist.min(),dist.max()],4),flush=True)
    df=pd.DataFrame(out)
    df.to_csv(DATA/tag/'audit.csv',index=False)
    if len(df):print(df[df.gap<.5].groupby(['seed','name']).sep.agg(['min','max','size']).round(3))
if __name__=='__main__':audit()
