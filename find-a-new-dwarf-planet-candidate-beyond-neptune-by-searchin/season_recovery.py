"""Geometric recovery for the separate two-window search."""
import itertools
from survey_inject import simulate
from survey_seasons import build, ROOT, pd, np


def dates(tile):
    d=pd.read_csv(ROOT/'pairs'/f'{tile:04d}.sources.csv.bz2')
    t=d.groupby(d.mjd.astype(int)).mjd.min().to_numpy()
    return np.array([v for v in itertools.combinations(t,4)
                     if 2<v[1]-v[0]<105 and 2<v[3]-v[2]<105 and
                     v[2]-v[1]>140 and v[3]-v[0]<1200])


def run():
    fn=build()
    results=[]
    rng=np.random.default_rng(157)
    for tile in [0,1]:
        x,sky,d=simulate(tile,5000,rng,dates(tile))
        noise=rng.normal(size=sky.shape)
        for sd in [0.,.12,.25]:
            x[:,:,1:3]=sky+sd*noise
            counts=np.zeros((len(x),6),dtype='i8')
            for p,c in zip(x,counts):
                rc=fn(p.ctypes.data,4,b'/dev/null',c.ctypes.data,1200.)
                if rc:raise ValueError(rc)
            q=d.copy()
            q['sigma']=sd
            q['passed']=counts[:,-1]
            results.append(q)
    full=pd.concat(results,ignore_index=True)
    full.to_csv(ROOT/'season-injection.csv.gz',index=False)
    for radius in [np.inf,.86]:
        q=full[(full.dist>=60)&(full.radius<=radius)]
        print('geometric radius',radius)
        print(q.groupby(['near','sigma']).passed.agg(['size','sum','mean']).round(4).to_string())
        print(q.groupby('sigma').passed.agg(['size','sum','mean']).round(4).to_string())


if __name__=='__main__':run()
