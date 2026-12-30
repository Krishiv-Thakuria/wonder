"""Time-shift the smooth trajectory, preserving all measured frequencies and drifts."""
from radio_orbit import query, FIG, OUT, LIGHT, np, pd
from scipy.interpolate import CubicSpline


def peak_span(hz,scan,width=8.):
    # Scan by frequency. Count distinct visits, never individual lines
    # within the same visit, in a window of fixed total width.
    if len(hz)==0:return 0
    order=np.argsort(hz)
    v=hz[order]
    s=scan[order]
    end=np.searchsorted(v,v+width,side='right')
    best=1
    for i in np.flatnonzero(end-np.arange(len(end))>1):
        if end[i]-i>best:
            best=max(best,len(np.unique(s[i:end[i]])))
    return best


def run():
    t=pd.read_csv(FIG/'scans.csv')
    z=t[t.utc.str.startswith('2025-11-27')].reset_index(drop=True)
    a=pd.DataFrame(dict(np.load(OUT/'on.npz')))
    a=a[a.day==20251127].copy()
    assert z.scan.tolist()==list(range(18,34))
    # Calculate a smoothly varying family of alternate velocities and
    # accelerations over the full search day plus 12 hours either side.
    jd=np.arange(61005.5,61006.9,.0125)+2400000.5
    knots=np.concatenate([query(times,'shift')[:,2] for times in np.array_split(jd,3)])*1000
    spline=CubicSpline(jd-2400000.5,knots)
    orig=z.mjd.to_numpy()
    duration=z.duration.to_numpy()
    def model(offset):
        start=orig+offset/1440.
        rv=spline(start)
        acc=(spline(start+duration/86400)-rv)/duration
        return rv,acc
    x,y=model(0.)
    print('Interpolation check, max m/s and m/s^2',max(abs(x-z.rv_ms)),max(abs(y-z.accel)))
    idx=a.scan.to_numpy()-18
    diff=(a.mjd.to_numpy()-orig[idx])*86400
    freq=a.hz.to_numpy()
    slope=a.slope.to_numpy()
    step=a.drift_grid.to_numpy()
    rows=[]
    for delta in range(-720,721):
        rv,acc=model(delta)
        valid=abs(slope+acc[idx]*freq/LIGHT)<=2*step
        k=idx[valid]
        rest=freq[valid]/(1-(rv[k]+acc[k]*diff[valid])/LIGHT)
        rows.append(dict(offset_min=delta,matched=len(k),**{
            f'scans_{w}Hz':peak_span(rest,k,w) for w in [4,8,16,32]}))
    q=pd.DataFrame(rows)
    print(q.groupby('scans_8Hz').size())
    print('real',q[q.offset_min==0].to_string(index=False))
    print('distant',q[abs(q.offset_min)>=60].groupby('scans_8Hz').size())
    q.to_csv(FIG/'time_shifts.csv',index=False)


if __name__=='__main__':run()
