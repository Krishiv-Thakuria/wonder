"""Withhold two apparent distant-source alerts from each rapid Rubin track."""
from rubin_burstcheck import *
from pathlib import Path

dest=Path('measurements/rubin-bursts')
trials=[989,965,1333]

def freeze():
    q=out/'cosmos'
    dest.mkdir(exist_ok=True)
    table=pd.read_csv(q/'fit.csv').set_index('trial')
    for trial in trials:
        w=q/'reviews'/str(trial)
        f=pd.read_csv(w/'input.csv')
        g=pd.read_csv(next(w.glob('fast-*.csv')))
        cols=['measurement_id','mjd','ra','dec','band','sig','V']
        f[cols].to_csv(dest/f'far-{trial}.csv',index=False)
        g[cols].to_csv(dest/f'fast-{trial}.csv',index=False)
    summary=[]
    for b in ['equinox','cosmos']:
        folder=out/b
        files=sorted((folder/'between').glob('*.npz'))
        counts=np.sum([np.load(f)['counts'] for f in files],axis=0)
        summary.append(dict(region=b,bins=len(pd.read_csv(folder/'input.csv.gz')),tested=counts[0],
            eligible=counts[1],triple_hits=counts[-1],fitted_sets=len(pd.read_csv(folder/'fit.csv'))))
    pd.DataFrame(summary).to_csv(dest/'counts.csv',index=False)

def replay():
    for trial in trials:
        f=pd.read_csv(dest/f'far-{trial}.csv')
        g=pd.read_csv(dest/f'fast-{trial}.csv')
        # These sigmas already include the burst review floor.
        s=profile(f,nr=3401,nv=31,site='X05',bounds=(65.,160.))
        y=s.iloc[0]
        shared=g.measurement_id.isin(f.measurement_id).to_numpy()
        assert shared.sum()==2
        center=g.loc[~shared,['ra','dec']].mean().to_numpy()
        v=project(g[['ra','dec']].to_numpy(),center)
        t=(g.mjd.to_numpy()-g.loc[~shared,'mjd'].mean())*24.
        design=np.c_[np.ones(len(t)),t,.5*t**2]
        coef=np.linalg.lstsq(design[~shared],v[~shared],rcond=None)[0]
        gap=norm(design@coef-v)
        speed=norm(coef[1])
        rms=np.sqrt(np.mean(gap[~shared]**2))
        print('case',trial,'distant',len(f),'r',round(y.r,2),'RMS',round(y.rms,3),'proxy H',round(y.H,3))
        print('other alerts',sum(~shared),'hours',round(np.ptp(t[~shared]),3),'arcsec/h',round(speed,3),
              'RMS',round(rms,4),'excluded residuals',gap[shared].round(4))
        assert speed>27 and rms<.19 and gap[shared].max()<.45
if __name__=='__main__':replay()
