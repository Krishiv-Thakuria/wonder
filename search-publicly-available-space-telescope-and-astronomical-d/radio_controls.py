"""Host-level, visit-preserving control tests for the Price et al. event subset."""
import numpy as np
import pandas as pd
from radio_stars import FIG,OUT,events,LIGHT


def randomize(z,tab,trials=20000):
    # Shuffle the predicted line-of-sight accelerations between visits
    # in the same receiver. All events of each visit stay together.
    rng=np.random.default_rng(332052)
    z=z[z.mjd.notna()].copy()
    sci=[]
    for band,g in z.groupby('band'):
        q=tab[tab.band==band].set_index('file')
        ix=q.index.get_indexer(g.file)
        assert min(ix)>=0
        f=g.mhz.to_numpy()*1.e6/LIGHT
        rate=g.drift.to_numpy()
        perm=q.acc.to_numpy()
        solo=g.solo.to_numpy()
        unit=g[['file','group']].groupby(['file','group']).ngroup().to_numpy()
        def score(v):
            mask=abs(v[:,ix]*f-rate)<=.01
            return np.array([mask.sum(axis=1),np.array([len(np.unique(unit[x])) for x in mask]),
                (mask&solo).sum(axis=1),np.array([len(np.unique(ix[x&solo])) for x in mask])]).T
        observed=score(perm[None,:])
        samples=[observed]
        for i in range(trials//200):
            p=np.argsort(rng.random((200,len(perm))),axis=1)
            samples.append(score(perm[p]))
        sci.append(np.vstack(samples))
    a=np.sum(sci,axis=0)
    out=[]
    for label,col in zip(['events','groups','isolated_events','isolated_visits'],a.T):
        obs=col[0]
        vals=col[1:]
        out.append(dict(test=label,observed=obs,trials=len(vals),as_high=sum(vals>=obs),
               plus=(1+sum(vals>=obs))/len(col),median=np.median(vals),lo=np.quantile(vals,.025),hi=np.quantile(vals,.975)))
    t=pd.DataFrame(out)
    t.to_csv(FIG/'host_controls.csv',index=False)
    print(t.to_string(index=False))
    return a


def harmonics(d):
    # Exploratory check for nearly integer multiples of a common clock
    # close to one MHz. Require distinct integers. This window was chosen
    # after seeing the AF Lep list, so counts are descriptive only.
    z=d.copy()
    z['n']=np.rint(z.mhz).astype(int)
    z['clock']=z.mhz*1.e6/z.n
    z=z[abs(z.clock-1.e6)<80].copy()
    families=[]
    for f,q in z.groupby('file'):
        q=q.sort_values('clock')
        if len(q)<3:continue
        freq=q.clock.to_numpy()
        k=q.n.to_numpy()
        ends=np.searchsorted(freq,freq+.006,'right')
        subsets=[np.arange(i,j) for i,j in enumerate(ends) if j-i>=3 and len(set(k[i:j]))>=3]
        if not subsets:continue
        best=max(subsets,key=lambda v:len(set(k[v])))
        t=q.iloc[best].copy()
        clock=(t.mhz*1e6@t.n)/(t.n@t.n)
        t['fitted_spacing']=clock
        t['residual_hz']=t.mhz*1.e6-clock*t.n
        families.append(t)
    f=pd.concat(families)
    f.to_csv(FIG/'clock_families.csv',index=False,float_format='%.15g')
    print(f.groupby('source').agg({'n':'nunique','fitted_spacing':'first','residual_hz':['min','max']}))
    af=f[f.source=='HIP25486']
    print(af[['mhz','drift','n','clock','residual_hz']].to_string(index=False))
    return af


def repeats(z):
    rows=[]
    for (hip,band),g in z[z.mjd.notna()].groupby(['hip','band']):
        if g.file.nunique()<2:continue
        a=g.bary_hz.to_numpy()
        allowed=(g.mjd.to_numpy()[:,None]<g.mjd.to_numpy()[None,:])
        delta=abs(a[:,None]-a[None,:])
        delta[~allowed]=np.inf
        i,j=np.unravel_index(delta.argmin(),delta.shape)
        v,w=g.iloc[i],g.iloc[j]
        rows.append(dict(name=v.hostname,hip=hip,band=band,files=g.file.nunique(),
           event_count=len(g),min_difference_hz=delta[i,j],direct_hz=abs(v.mhz-w.mhz)*1.e6,
           mjd1=v.mjd,mjd2=w.mjd,slope_error1=v['diff'],slope_error2=w['diff']))
    result=pd.DataFrame(rows)
    print(result.round(2).to_string(index=False))
    result.to_csv(FIG/'host_repeats.csv',index=False,float_format='%.13g')


if __name__=='__main__':
    z=pd.read_csv(FIG/'planet_hosts.csv')
    v=pd.read_csv(OUT/'host_visits.csv')
    randomize(z,v)
    harmonics(events())
    repeats(z)
