"""Check the unflagged 109.6 au association against short-lived NSC objects."""
import argparse
import red_follow as follow
from red_follow import Fit,cols,np,pd,dates,fetch,AS,norm,vec,holdout,saved,out

name='red-109'


def model(live):
    z=pd.read_csv(out/'z-refit.csv' if live else saved/'z-last-refit.csv')
    r=z[z.path=='a31ba547cf6b3b'].iloc[0]
    d=pd.read_csv(out/'z-six.csv' if live else saved/'z-last-positions.csv').set_index('id').loc[r.ids.split()].sort_values('mjd')
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.20,epoch=r.epoch,limits=(55000,60900)).solve(r[cols].values.astype(float))
    print(d[['mjd','filter','V','flags','mag','err']].round(4).to_string(),flush=True)
    print('fit',f.rms,'distance',norm(f.state[:3]),'span',np.ptp(d.mjd),flush=True)
    return d,f


def run(live):
    follow.name=name
    d,f=model(live)
    if live:
        a=dates(d,f)
        q=fetch(a)
        a[['expnum','mjd','mid','ra0','dec0','day','sigma','dist','margin']].to_csv(out/(name+'-dates.csv'),index=False)
        q.to_csv(out/(name+'-objects.csv'),index=False)
    else:
        a=pd.read_csv(saved/(name+'-dates.csv'))
        q=pd.read_csv(saved/(name+'-objects.csv'))
    p=f.predict(a.mid.values,'W84')[0]
    assert max(AS*norm(vec(*p.T)-vec(a.ra0,a.dec0)))<.005
    print('exposures',len(a),'dates',a.day.nunique(),'deep',sum(a.margin>.5),'deep dates',a[a.margin>.5].day.nunique())
    follow.analyze(d,f,a,q)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    run(p.parse_args().live)
