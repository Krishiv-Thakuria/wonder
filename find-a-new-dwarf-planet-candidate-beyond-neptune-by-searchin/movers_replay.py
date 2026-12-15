"""Replay the apparent four-date Sloan orbits with numerical gravity and DR10."""
from movers_confirm import *
from orbit import Fit

saved=Path('measurements')


def freeze():
    w=folder/'blind'
    b=pd.read_csv(w/'local-packets.csv',dtype={'code':str})
    z=pd.read_csv(w/'local-tested.csv')
    a=pd.read_csv(w/'input.csv.gz',dtype={'objID':str},low_memory=False)
    props=['id','run','camcol','field','rmag','gmag','imag','rowV','colV','e_Vel','Vel','R2']
    b=b.merge(a[props],on='id',how='left',validate='many_to_one')
    b.to_csv(saved/'sloan-moving-positions.csv',index=False)
    z.to_csv(saved/'sloan-moving-refits.csv',index=False)
    p=pd.read_csv(w/'local-dr10.csv')
    p.to_csv(saved/'sloan-moving-images.csv',index=False)
    q=pd.read_csv(folder/'controls'/'confirmed.csv')
    q.to_csv(saved/'sloan-moving-controls.csv',index=False)


def replay():
    d=pd.read_csv(saved/'sloan-moving-positions.csv',dtype={'code':str})
    t=pd.read_csv(saved/'sloan-moving-refits.csv')
    h=pd.read_csv(saved/'sloan-moving-images.csv')
    print('separate fourth date controls',len(pd.read_csv(saved/'sloan-moving-controls.csv')))
    print('four-date sets',len(t),'passing',sum(t.ok))
    for seed,g in d.groupby('seed'):
        r=t[t.seed==seed].iloc[0]
        fit=Fit(g.mjd.values,'645',g.ra.values,g.dec.values,.30,epoch=r.epoch).solve(r[cols].values.astype(float))
        assert abs(fit.rms-r.rms)<.001
        obs=vec(g.ra,g.dec)
        times=g.mjd.to_numpy()
        u=fit.predict(np.r_[times-.02,times+.02],'645')[0]
        rate=AS*(vec(*u[4:].T)-vec(*u[:4].T))/.96
        rate=np.einsum('nij,nj->ni',basis(obs)[:,:2],rate)
        measured=g[['rowV','colV']].values
        q=h[h.seed==seed].copy()
        assert set(q.id)==set(g.id)
        best=q[q.sep<.75].groupby('id').sn.max()
        print(seed,'rms',round(fit.rms,4),'distance',round(elements(fit.state)['r'],2),
              'measured rate',norm(measured).round(2),'predicted',norm(rate).round(2),
              'strongest central signal within each set of bands',best.round(2).tolist())
        assert (best>5).sum()==4
    print('images',h.id.nunique(),'bands',len(h),'above 5',int(sum(h.sn>5)),'inside .75 arcsec',sum(h.sep<.75))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    replay()
