"""One of the putative 72 au detections is predicted by a 3 au foreground track."""
from rubin_singlegroups import *
from orbit import Fit
from pathlib import Path
dest=Path('measurements/rubin-single92')
seed=[171141216001851393,171141216136069123,171141237098152000,
      171145617787584836,171145624766906500,171167604857110558]

def fit(d):
    f=Fit(d.utc,'X05',d.ra,d.dec,np.hypot(d.sig,.05),limits=(61330.,61400.))
    return f.solve(f.initial(3.0))

def check(f,d):
    t,j=np.unique(d.utc.to_numpy(),return_inverse=True)
    u=f.predict(t,'X05')[0]
    return AS*norm(vec(d.ra,d.dec)-vec(*u[j].T))

def freeze():
    dest.mkdir(exist_ok=True)
    a=pd.read_csv(home/'92'/'points.csv')
    d=pd.read_csv(home/'xmm.csv.gz')
    b=d[d.measurement_id.isin(seed)]
    assert len(b)==6
    for i in range(4):
        gap=check(fit(b),d)
        c=d[gap<1.].copy()
        if set(c.measurement_id)==set(b.measurement_id):break
        b=c
    assert len(b)==11
    b.to_csv(dest/'foreground.csv',index=False)
    a.to_csv(dest/'proposed.csv',index=False)
    counts=[]
    for w in sorted((home/'between').glob('*.npz')):
        with np.load(w) as h:
            counts.append([w.stem]+h['counts'].tolist())
    pd.DataFrame(counts,columns=['start','pairs','velocity','groups','triples']).to_csv(dest/'counts.csv',index=False)

def replay():
    a=pd.read_csv(dest/'proposed.csv')
    b=pd.read_csv(dest/'foreground.csv')
    assert set(a.measurement_id)&set(b.measurement_id)=={seed[2]}
    p=profile(a,nr=7801,nv=53,site='X05')
    r=p.iloc[0]
    print('elliptic screen',len(p),'r',r.r,'proxy',r.H,'RMS',r.rms,'chi2',r.chi)
    g=Fit(a.mjd,'X05',a.ra,a.dec,a.sig,epoch=r.epoch).solve(r[statecols].to_numpy(float))
    print('unconstrained e',elements(g.state)['e'])
    assert elements(g.state)['e']>1. and 70<r.r<74
    x=b[b.measurement_id!=seed[2]]
    y=b[b.measurement_id==seed[2]]
    assert np.allclose(y[['ra','dec']].to_numpy(),a[['ra','dec']].to_numpy()[0],rtol=0,atol=1.e-8)
    f=fit(x)
    el=elements(f.state)
    print('other alerts',len(x),'nights',x.utc.astype(int).nunique(),'RMS',f.rms,'distance',el['r'])
    gap=check(f,y)[0]
    print('left out shared measurement',seed[2],gap,'arcsec')
    assert 3.1<el['r']<3.2 and gap<.08 and f.rms<.09
    early=fit(b[b.measurement_id.isin(seed)])
    test=check(early,b[~b.measurement_id.isin(seed)])
    print('six-position search predicts five later alerts',test.round(4))
    assert test.max()<.4
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    replay()
