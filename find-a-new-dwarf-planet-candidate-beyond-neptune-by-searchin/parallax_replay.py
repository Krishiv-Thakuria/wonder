"""Reproduce the mixed-observatory orbits, including the held-out label tests."""
from parallax_archive import *
import argparse
saved=Path('measurements')
tag='parallax-mixed-'
def save(k,x):
    x.to_csv(saved/(tag+k+'.csv'),index=False)
def load_table(k):
    return pd.read_csv(saved/(tag+k+'.csv'))
def freeze():
    d,w=combined()
    a=pd.read_csv(folder/'fixed.csv')
    assert np.array_equal(a.trial,a.index)
    ix=np.unique(np.fromstring(' '.join(a.ids),sep=' ',dtype=int))
    b=positions(d.loc[ix],w)
    save('observations',b)
    save('groups',d.loc[ix])
    save('counts',pd.read_csv(folder/'fields.csv'))
    save('seeds',pd.read_csv(folder/'seeds.csv.gz'))
    save('fits',a)
    t=pd.concat([pd.read_csv(folder/(k+'.csv')) for k in ['shared','predicted']],ignore_index=True)
    t=t.drop_duplicates(['trial','code','mjd','name','ra','dec'])
    save('tests',t)
def run(full):
    a,b,t,s,n,y=map(load_table,['fits','observations','tests','seeds','counts','groups'])
    assert n.refined.sum()==len(a)==len(s)
    assert (s.ids==a.ids).all()
    print('totals',n.drop(columns=['ra','dec','rows']).sum().to_dict(),flush=True)
    q=a[(a.p>.0001)&(a.e<1)]
    good=q[q.p>.01]
    bright=good[good.H<5.5]
    z=t[(t.sep<4)|(t.z<5)]
    bad=t[(t.same)&(t.z>8)]
    print('bound above 0.0001',len(q),'above .01',len(good),'bright',len(bright),'tested',len(t))
    print('predictions retained',len(z),'trials',z.trial.nunique(),'closest',z.sep.min(),'best z',z.z.min())
    print('trials with label conflicts',bad.trial.nunique(),'bright',bright.trial.isin(bad.trial).sum())
    print('bright with retained predictions',bright.trial.isin(z.trial).sum())
    assert z.sep.min()>1.5 and not bright.trial.isin(z.trial).any()
    gravity=Gravity(48480.,61800.)
    sample=a if full else a[a.trial.isin(set(z.trial)|{2,416,498,529})]
    for j,r in sample.iterrows():
        ids=list(map(int,r.ids.split()))
        p=b[b.uid.isin(ids)].sort_values('mjd')
        assert len(p)==r.n
        f=corrected(p,s.loc[j],gravity)
        assert abs(f.rms-r.rms)<.0002 and abs(norm(f.state[:3])-r.r)<.005,(j,f.rms,r.rms)
        expected=chi2.sf(f.chi2,len(p)*2-6)
        assert abs(expected-r.p)<.0008
        mag=np.nanmedian(p.V-5*np.log10(r.r*norm(f.state[:3]-f.obs)))
        assert abs(mag-r.H)<.002
        u=t[t.trial==j]
        if not len(u):continue
        assert np.min(abs(p.mjd.to_numpy()[:,None]-u.mjd.to_numpy()))>.45
        rd,c,_=f.predict(u.mjd.to_numpy(),u.code.to_numpy())
        v=vec(*rd.T)
        xy=AS*np.einsum('nij,nj->ni',basis(v)[:,:2],vec(u.ra,u.dec)-v)
        d=np.sqrt(np.einsum('ni,nij,nj->n',xy,np.linalg.inv(c+.30**2*np.eye(2)),xy))
        np.testing.assert_allclose(norm(xy),u.sep.to_numpy(),atol=.015,rtol=1e-5)
        np.testing.assert_allclose(d,u.z.to_numpy(),atol=.05,rtol=.002)
        if j==2:
            print('trial 2',r.groups,r.r,mag,r.rms)
            print(u.groupby('name').sep.agg(['count','min','max']).round(3))
    print('refit and checked',len(sample),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--all',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    run(a.all)
