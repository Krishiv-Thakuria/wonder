"""Independent DECam image constraints on three bright COSMOS solutions."""
from cosmos_check import saved,w,fitted
from south_extra_images import name,out,request,frames,recover,score,cols,Fit,ROOT,np,pd,argparse
from sky import elements
from pathlib import Path


def models():
    for key in ['56-0-328','56-8400-546']:
        a=pd.read_csv(name('trials'))
        b=pd.read_csv(name('positions'))
        r=a[a.case==key].iloc[0]
        x=b[b.case==key].sort_values('mjd')
        f=Fit(x.mjd.values,'W84',x.ra.values,x.dec.values,.2,epoch=r.epoch,
              limits=(53000,62500)).solve(r[cols].to_numpy(dtype=float))
        yield 'edge-'+key,x,f,out
    a=pd.read_csv(saved/'cosmos-trials.csv')
    r=a[a.trial==5768].iloc[0]
    j=pd.read_csv(saved/'cosmos-starts.csv').set_index('trial').loc[5768]
    x=pd.read_csv(saved/'cosmos-all.csv').set_index('id').loc[r.ids.split()+[r.extra]].reset_index()
    f=fitted(x,j[cols].values.astype(float),j.epoch)
    yield 'exchange-1-5768',x,f,w


def freeze():
    z=[]
    for tag,x,f,p in models():
        a=pd.read_csv(p/(tag+'-legacy.csv'))
        c=pd.read_csv(p/(tag+'-injections.csv'))
        d=pd.read_csv(p/'support'/(tag+'-pred.csv'))
        q=a.merge(d[['expnum','ra','dec','mid']],left_on='exp',right_on='expnum',validate='one_to_one')
        t=q[['exp','band','mid','ra','dec','sigma','expected','sn']].merge(
                c[['exp','n','nominal_gt5','dim_gt5','nominal_median','dim_median']],how='left',on='exp')
        z.append(t.assign(tag=tag))
    pd.concat(z,ignore_index=True).to_csv(saved/'cosmos-repeat.csv',index=False)


def check(images):
    z=pd.read_csv(saved/'cosmos-repeat.csv')
    folder=ROOT/'cosmos-verification'
    if images:(folder/'support').mkdir(exist_ok=True,parents=True)
    for tag,x,f,_ in models():
        p=z[z.tag==tag].copy()
        assert len(x)==5
        assert np.min(abs(p.mid.values[:,None]-x.mjd.values))>.6
        u,c,_=f.predict(p.mid.values,'W84')
        np.testing.assert_allclose(p[['ra','dec']].values,u,rtol=0.,atol=1.e-7)
        np.testing.assert_allclose(p.sigma,np.sqrt(np.linalg.eigvalsh(c)[:,1]),rtol=1.e-4)
        print(tag,'r',round(elements(f.state)['r'],2),'rms',round(f.rms,4))
        print(p[['exp','mid','band','expected','sn','sigma','n','nominal_gt5','dim_gt5']].round(3).to_string(index=False))
        if not images:continue
        p.assign(expnum=p.exp).to_csv(folder/'support'/(tag+'-pred.csv'),index=False)
        rows=[]
        for r in p.itertuples():
            file=request('season-'+tag+'-'+str(r.exp),r.ra,r.dec,size=144)
            g=next(h for h in frames(file) if h[0]['expnum']==r.exp)
            obs=score(g,[r.ra,r.dec])
            np.testing.assert_allclose(obs['sn'],r.sn,atol=.01)
            rows.append(dict(target=True,expected=r.expected,pred_exp=r.exp,sigma=r.sigma,**obs))
        pd.DataFrame(rows).to_csv(folder/(tag+'-legacy.csv'),index=False)
        recover(tag,folder=folder,fitted=(f,x))
        m=pd.read_csv(folder/(tag+'-injections.csv'))
        keep=['exp','n','nominal_gt5','dim_gt5']
        np.testing.assert_array_equal(m[keep].values,p.dropna(subset=['n'])[keep].values)
    print('positions',len(z),'sensitivity tested',z.n.count(),'injections each level',int(z.n.sum()),
          'detected nominal',int(z.nominal_gt5.sum()),'dim',int(z.dim_gt5.sum()),'max absolute',z.sn.abs().max())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--images',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    check(a.images)
