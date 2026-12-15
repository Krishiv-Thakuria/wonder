"""Use only measurements from before 2023 to predict late 2023 through 2025."""
import argparse
from fink_known import solve
from ztf_rumina import archive,Catalog,site,state,saved,Fit,out,vec,norm,AS,np,pd
from ztf_extra import cols


def main(live):
    a=pd.read_csv(saved/'rumina-positions.csv').sort_values('mjd')
    if live:
        cat=Catalog()
        j=next(j for j,n in enumerate(cat.name) if n.endswith(' Rumina'))
        old=archive('145451')
        old=old[old['mjd']<59945.]
        g=solve(old,state(cat,j),cat.t[j])
        print('archive fit',len(old),'min',old['mjd'].min(),'max',old['mjd'].max(),'rms',g.rms)
        a['epoch']=g.epoch
        a[cols]=g.state
    else:
        a=pd.read_csv(saved/'rumina-prior.csv')
        g=Fit(a.mjd.values,site,a.ra.values,a.dec.values,.2,epoch=a.epoch.iloc[0],limits=(60000,61600))
        g.state=a[cols].to_numpy()[0]
        g.cov=np.eye(6)
    xy=g.predict(a.mjd.values,site)[0]
    err=AS*norm(vec(*xy.T)-vec(a.ra,a.dec))
    print('predictions',len(a),'RMS',np.sqrt(np.mean(err**2)),'max',max(err))
    if live:
        a['prediction']=err
        a[['id','mjd','ra','dec','epoch',*cols,'prediction']].to_csv(out/'prior.csv',index=False)
    else:
        np.testing.assert_allclose(err,a.prediction,atol=1.e-4)
        assert max(err)<1.5


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    main(p.parse_args().live)
