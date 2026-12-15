"""Propagate published OpenRSI positions to proposed DAD counterparts."""
from dad_cards import *
from orbit import Fit
from sky import elements
from pathlib import Path

saved=Path('measurements')


def freeze():
    a=pd.read_csv(base/'hf-near.csv')
    d=sample()
    keep=['key','movid','mjd','ra','dec','mag']
    b=a[['card','key','H']].merge(d[keep],on='key')
    assert b[['card','key']].drop_duplicates().shape[0]==len(a)
    b.to_csv(saved/'dad-card-observations.csv',index=False)


def compare():
    d=pd.read_csv(saved/'dad-card-observations.csv')
    h=get('').set_index('id')
    records=[]
    for name,items in d.groupby('card'):
        m=get(name).sort_values('mjd_utc')
        p=h.loc[name]
        r=p.a_au*(1-p.e**2)/(1+p.e*np.cos(np.deg2rad(p.true_anomaly_deg)))
        f=Fit(m.mjd_utc.values,m.site.values.astype('S3'),m.ra.values,m.dec.values,
              m.sigma_arcsec.clip(.09,.4).fillna(.17).values,limits=(56200.,61600.))
        f.solve(f.initial(r))
        for key,u in items.groupby('key'):
            pos,c,_=f.predict(u.mjd.values,'W84')
            err=AS*norm(vec(u.ra,u.dec)-vec(*pos.T))
            gap=np.min(abs(u.mjd.values[:,None]-m.mjd_utc.values),axis=1)
            records.append(dict(card=name,key=key,movid=u.movid.iloc[0],public=len(m),arc=np.ptp(m.mjd_utc),
                rms=f.rms,r=elements(f.state)['r'],N=len(u),worst=max(err),median=np.median(err),
                shared=sum((gap<15/86400)&(err<1.5)),separate=sum(gap>.6),
                sigma=max(np.sqrt(np.linalg.eigvalsh(c)[:,1])),H=u.H.iloc[0]))
        print('checked',name,'tracks',len(records),flush=True)
    return pd.DataFrame(records)


def report(result):
    z=result[(result.worst<1.)&(result.rms<.35)]
    print('compared',len(result),'prior objects',result.card.nunique(),'all within 1',len(z),
        'objects',z.card.nunique(),'positions',z.N.sum(),'shared',z.shared.sum(),
        'no shared exposure',sum(z.shared==0),'separate dates',z.separate.sum(),'prior H min',z.H.min())
    print(z[z.N==z.separate][['card','movid','N','rms','worst','sigma','H']].round(3).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    p.add_argument('--refit',action='store_true')
    a=p.parse_args()
    if a.freeze:freeze()
    path=saved/'dad-card-fit.csv'
    if a.freeze or a.refit:
        tab=compare()
        if a.freeze:tab.to_csv(path,index=False)
        else:
            truth=pd.read_csv(path)
            assert (tab[['card','key']]==truth[['card','key']]).all().all()
            np.testing.assert_allclose(tab.worst,truth.worst,rtol=.0001,atol=.0002)
    else:tab=pd.read_csv(path)
    report(tab)
