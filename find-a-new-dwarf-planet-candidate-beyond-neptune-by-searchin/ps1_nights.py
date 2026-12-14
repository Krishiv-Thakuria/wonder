"""Use equal weight per night for fixed-prediction Pan-STARRS controls."""
from fink_decams import ROOT
import numpy as np,pandas as pd
from pixels import mad
def average(x):
    count=np.isfinite(x).sum(axis=0)
    return np.divide(np.nansum(x,axis=0),count,out=np.full(x.shape[1],np.nan),where=count>0)
def get(folder,part):
    d=pd.read_csv(folder/(part+'.csv'))
    t=np.load(folder/(part+'.npz'))
    i=np.flatnonzero(abs(t['grid'])<1.e-8)[0]
    z=t['signal'][:,:,i]
    np.testing.assert_allclose(d.fixed.values,z[:,0],equal_nan=True)
    return d,z,t['offsets']

def run(tag):
    folder=next(ROOT.glob('cone*/'+tag+'-warps'))
    d,z,ref=get(folder,'images')
    batches=[('first',d,z)]
    if (folder/'remaining.npz').exists():
        e,w,off=get(folder,'remaining')
        np.testing.assert_allclose(off,ref)
        assert not set(e.mjd.round(5))&set(d.mjd.round(5))
        batches.extend([('other',e,w),('all',pd.concat([d,e],ignore_index=True),np.vstack([z,w]))])
    for name,data,raw in batches:
        # Require a valid central position. A night only contributes once,
        # even when several detections share the identical underlying sky.
        good=np.isfinite(raw[:,0])
        b=data[good].reset_index(drop=True)
        v=raw[good]
        days=b.mjd.astype(int)
        agg=np.array([average(v[days==day]) for day in np.unique(days)])
        year=b.groupby(days).year.first().to_numpy()
        def evaluate(x):
            s=average(x)
            valid=np.isfinite(s)&(np.sum(np.isfinite(x),axis=0)>=len(x)*.8)
            q=s[valid]
            return dict(nights=len(x),mean=q[0],score=(q[0]-np.median(q[1:]))/mad(q[1:]),
                        higher=int(sum(q[1:]>=q[0])),controls=int(len(q)-1))
        print(tag,name,'valid exposures',len(b),'positive nights',sum(agg[:,0]>0),flush=True)
        stats=[dict(year='all',**evaluate(agg))]
        for y in np.unique(year):
            stats.append(dict(year=str(y),**evaluate(agg[year==y])))
        print(pd.DataFrame(stats).round(3).to_string(index=False),flush=True)
        drop=[evaluate(agg[year!=y]) for y in np.unique(year)]
        print('worst after dropping one year',max(x['higher'] for x in drop),
              'min score',round(min(x['score'] for x in drop),3),flush=True)
        pd.DataFrame(stats).to_csv(folder/(name+'-night-scores.csv'),index=False)
if __name__=='__main__':
    import sys
    for name in sys.argv[1:] or ['2025_MA352','2025_MG352']:run(name)
