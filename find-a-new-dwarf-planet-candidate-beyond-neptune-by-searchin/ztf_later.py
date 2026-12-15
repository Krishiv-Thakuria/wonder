"""Test a preselected path from 2018 in the following ZTF season."""
from ztf_paths import *
from ztf_pixels import profile,center
from sky import basis,observer,tdb,norm,AS,vec

def collect():
    prepare(70,False)
    zt.detection=lambda k,live:fit(70)
    zt.meta=lambda *args:meta(28.64,26.02,58690.,58900.,1.65)
    zt.collect(701,24)

def shift(g,a):
    u,du,_=g.evaluate(g.state,tdb(a.mjd.values),observer(a.mjd.values,'I41'))
    assert max(norm(u-vec(a.lon,a.lat))*AS)<.03
    mat=AS*np.einsum('nij,njk->nik',basis(u)[:,:2],du)@np.linalg.cholesky(g.cov)
    z=np.random.default_rng(1783).normal(size=(1800,6))
    z[900:]*=2.
    return np.einsum('nij,kj->nki',mat,np.vstack([np.zeros(6),z]))

def compare():
    g=fit(70)
    d=pd.read_csv(saved/'irsa-70-new-measured.csv')
    p=pd.read_csv(folder/'case701.csv').head(24)
    assert len(p)==24 and p.mjd.min()>d.mjd.max()+90
    off=pd.read_csv(saved/'irsa-70-new-offsets.csv')
    sh=off[['east','north']].values
    a=shift(g,d)
    k=np.argmin(norm(a-d[['all_dx','all_dy']].values[:,None,:]).max(axis=0))
    assert np.allclose(a[:,k],d[['all_dx','all_dy']])
    b=shift(g,p)[:,k]
    assert max(norm(b))<10
    frames=[]
    rows=[]
    for i,v in enumerate(p.itertuples()):
        fun,item=profile(v)
        h=fun(sh)
        q=fun(sh+b[i])
        item.update(fixed=h[0],selected=q[0],dx=b[i,0],dy=b[i,1])
        frames.append([h,q])
        rows.append(item)
    r=pd.DataFrame(rows)
    weight=r.expected.values.clip(1.,12.)
    z=np.einsum('ijk,i->jk',np.stack(frames).clip(-4.5,4.5),weight)/norm(weight)
    off=off[['east','north']].copy()
    off['fixed'],off['selected']=z
    for suffix,table in [('measured',r),('offsets',off),('plan',p)]:
        table.to_csv(saved/f'irsa-701-{suffix}.csv',index=False)

def review():
    a,b,p=[pd.read_csv(saved/f'irsa-701-{key}.csv') for key in ['measured','offsets','plan']]
    assert p.date.nunique()==len(a) and all(a.pid==p.pid)
    weight=a.expected.values.clip(1.,12.)
    for column in ['fixed','selected']:
        assert abs(np.dot(a[column].clip(-4.5,4.5),weight)/norm(weight)-b[column].iloc[0])<1e-6
        z=center(b[column].values)
        print(column,'test',round(z[0],3),'exceed',sum(z[1:]>=z[0]),'positive',sum(a[column]>0),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    if p.parse_args().live:collect();compare()
    review()
