"""Reproduce both blind VISTA motion searches and the predicted fifth night."""
from vista_fit import *
from pathlib import Path
import shutil
dest=Path('measurements')
pointings={'XMM':(35.55,-4.8),'CDFS':(53.,-27.9)}
def write_csv(x,name):
    x.to_csv(dest/f'vista-{name}.csv.gz',index=False,compression={'method':'gzip','mtime':0})
def read_csv(name):
    return pd.read_csv(dest/f'vista-{name}.csv.gz')
def freeze():
    m=pd.read_csv(home/'frames.csv')
    y=pd.read_csv(home/'neighbors.csv.gz')
    assert len(m)==30 and m.row.is_unique
    write_csv(m,'frames')
    write_csv(y,'neighbors')
    write_csv(pd.read_csv(home/'XMM-12'/'fitted.csv'),'fits')
    a=available()
    for name in pointings:
        part=a[a.target.str.startswith('201') if name=='XMM' else a.target.str.startswith('031')]
        assert len(part)==(12 if name=='XMM' else 18)
        x=select(data(part))
        write_csv(x[['id','row','mjd','ra','dec','V']],name)
def check(name,all_cases):
    x=read_csv(name)
    d,h,v=matches(x,pointings[name],88.,home/f'replay-{name}')
    print(name,len(x),'selected',len(h),'initial sets',flush=True)
    if name=='CDFS':
        assert len(h)==0
        return
    assert len(h)==262
    r=read_csv('fits')
    assert len(r)==65
    assert (r.ids.values==[' '.join(q) for q in d.id.to_numpy()[h.loc[r.trial,keys].values]]).all()
    if all_cases:
        full=screen(d,h)
        assert np.array_equal(full.trial,r.trial)
        np.testing.assert_allclose(full.rms,r.rms,atol=.0001)
        assert np.array_equal(full.extra.fillna(''),r.extra.fillna(''))
    tree=cKDTree(vec(d.ra,d.dec))
    events=[]
    for _,b in r.iterrows():
        if not all_cases and b.n==0 and b.sep>30:continue
        z=h.loc[b.trial]
        a=d.iloc[z[keys].to_numpy(int)]
        g=fit(a,1./z.g)
        assert abs(g.rms-b.rms)<.0001
        t,ix=np.unique(d.mjd,return_inverse=True)
        aj=abs(t-a.mjd.mean())<140
        pos,_,_=g.predict(t[aj],site)
        more=[]
        for j,indices in zip(np.flatnonzero(aj),tree.query_ball_point(vec(*pos.T),2./AS)):
            more.extend(k for k in indices if ix[k]==j and int(t[j]) not in a.mjd.astype(int).values)
        assert ' '.join(d.iloc[more].id)==(b.extra if b.n else '')
        for j in more:
            y=d.iloc[j]
            pred=g.predict([y.mjd],site)[0][0]
            err=AS*norm(vec(*pred)-vec(y.ra,y.dec))
            events.append(dict(trial=int(b.trial),object=b.near,held=y.id,miss=err,RMS=g.rms))
    result=pd.DataFrame(events)
    print('five dates',len(result),'objects',result.object.nunique())
    print(result.round(4).to_string(index=False))
    assert len(result)==5 and result.held.nunique()==5
    a=d[d.id.isin(result.held)].copy()
    g=fit(a,45.,free=True)
    print('joint RMS',round(g.rms,5),'days',round(np.ptp(a.mjd),4),'r',round(elements(g.state)['r'],3),flush=True)
def run(full):
    a=read_csv('frames')
    b=read_csv('neighbors')
    x=assess(a,b)
    print(x.groupby('target').agg(dict(row='size',covered='sum',matches='sum',shifted='sum',gap='min')))
    for k in pointings:check(k,full)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--all',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    run(a.all)
