"""Compare discovery-only and published solutions with a longer DECam arc."""
from rubin_prior import *

def combine(label):
    tag=label.split()[-1]
    q=pd.read_csv(saved/f'{tag}-matches.csv')
    r,u=reference(label)
    old,_=baseline(label)
    initial=pd.read_csv(saved/f'{tag}-state.csv').iloc[0]
    x=q[~q.shared]
    assert np.min(abs(x.mid.to_numpy()[:,None]-r.mid.to_numpy())*86400.)>3.
    d=np.r_[old,ground(r)]
    o=np.r_[d,ground(x)]
    assert len(np.unique(o['mjd']))==len(o)
    epoch=initial.epoch
    g=solve(o,initial[cols].to_numpy(float),epoch)
    years=np.array([u.year for u in Time(o['mjd'],format='mjd').datetime])
    print(label,'including published astrometry',len(o),'calendar years',len(set(years)),'rms',g.rms,'max',norm(g.res).max())
    print('arc',np.ptp(o['mjd']),'earlier by',d['mjd'].min()-o['mjd'].min(),'r',elements(g.state)['r'])
    for yr in sorted(set(years)):
        mask=years==yr
        f=solve(o[~mask],g.state,epoch)
        err,sig=offsets(f,o[mask])
        print(label,yr,mask.sum(),'max omitted error',err.max(),'predicted max sigma',sig.max(),flush=True)
    first=o['mjd'].argmin()
    mask=np.arange(len(o))!=first
    f=solve(o[mask],g.state,epoch)
    print('earliest omitted',offsets(f,o[~mask]),flush=True)
    return o,g

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('labels',nargs='*')
    a=p.parse_args()
    for label in a.labels or ['2025 NR189']:combine(label)
