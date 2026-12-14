"""Use the two motivating discoveries as controls for missed associations."""
from duplicate import archive
import numpy as np,pandas as pd
from sky import DATA,AS,norm,vec,stations
from tracks import tracklets,reflex
from triples import select,Link
from astropy.time import Time
from refit import makefit
from bridge import keys

names=['2017 HT119','2022 TW58']

def get(name):
    a=archive(name).copy()
    a=a[np.argsort(a['mjd'])]
    a=a[np.isin(a['code'],list(stations()))]
    a['name']=b'surrogate'
    print(name,len(a),'years',np.unique([d.year for d in Time(a['mjd'],format='mjd').datetime]),flush=True)
    t=pd.DataFrame.from_records(a)
    t['night']=(t.mjd-.5).astype(int)
    print(t.groupby(['code','night']).mjd.agg(['count','min','max']).round(4).to_string(),flush=True)
    return a
def control(name):
    from fourth import path
    from sky import daily_earth,elements
    import hashlib
    a=get(name)
    print('OBS80 SHA256',hashlib.sha256((DATA/(name.replace(' ','_')+'.obs80')).read_bytes()).hexdigest())
    d,ix=tracklets(a)
    s=reflex(d)
    print('visits',s[['code','mjd','hours','signif','rms']].round(4).to_string(index=False))
    for sn in (2.8,.5):
        z=select(s,sn)
        l=Link(z,maglim=6.5)
        hits=[q for j in range(len(z)) for q in l.search(j)]
        print('motion cut',sn,'accepted visits',len(z),'seeds',len(hits),'filter counts',l.counts)
        for q in hits:
            i=np.array([q[key] for key in ('i','j','k')])
            visits=z.iloc[i]
            obs=np.concatenate([ix[r.start:r.start+r.n] for r in visits.itertuples()])
            g=a[obs]
            dt=abs(a['mjd'][:,None]-visits.mjd.values).min(axis=1)
            b=a[dt>140]
            state=np.array([q[k] for k in keys])
            t=b['mjd']+.0008
            u=path(state,q['epoch'],t,daily_earth()(t))
            sep=norm(u-vec(b['ra'],b['dec']))*AS
            f=makefit(g,q['epoch'],state)
            rd,cov,_=f.predict(b['mjd'],b['code'])
            full=norm(vec(*rd.T)-vec(b['ra'],b['dec']))*AS
            accepted=sep<5
            joint=makefit(np.r_[g,b[accepted]],q['epoch'],f.state) if accepted.any() else None
            rms=lambda q: float(np.mean(q*q)**.5) if len(q) else np.nan
            print('test',i.tolist(),'training',len(g),'H',round(q['H'],3),'remote',len(b),
                  'within5',int(sum(accepted)),'closest',round(sep.min(),4),'training RMS',round(f.rms,4),
                  'held all',round(rms(full),4),'held in window',round(rms(full[accepted]),4),
                  'joint',round(joint.rms,4) if joint else np.nan,'a',round(elements(f.state)['a'],3),flush=True)

if __name__=='__main__':
    for n in names:control(n)
