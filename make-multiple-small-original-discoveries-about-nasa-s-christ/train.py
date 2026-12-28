"""Revisit the short-dip sample from Stauffer et al. 2015, Table 1.

Phase tests use a fixed 2.8 d, set by the 2011 Mon-6975 data. No tuning to
the TESS periodogram. Phase significance is exploratory after visual selection.
"""
import itertools
import numpy as np
from astropy.timeseries import LombScargle
from blink import bin_time, lc, localize, write_csv
from checks import check
from common import gaia, members, tess

OTHER = (378,566,1076,1131,1165,1580,6975)
PERIOD = 2.8
# Windows chosen from the curves. The 4384.10 window follows a gap.
DIPS = {
    6975: (4378.63,4381.48,4384.10,4386.85,4389.60),
    1165: (4380.43,4386.04,4388.82),
    378: (4385.49,),
    566: (4380.93,4385.85),
}


def position(n):
    m = members()
    if n == 6975:
        # The historical 2MASS position is closer to the NE source.
        return (99.9715833,10.0204722)
    if n == 1165:
        row = m.loc[4651]
        assert row["2MASS"]=="06404192+0943551"
    else:
        row = m[m.Mon==str(n)].iloc[0]
    return row.ra,row.dec


def phase_test(frame,field="core",period=PERIOD,nbins=28):
    """Exact relative rotation of four adjacent full cycles.

    Metric is the greatest minimum deficit at a common phase in the first four
    cycles. Slide the phase across all bins for every trial including the data.
    Cycle-internal light curves and empty bins rotate together.
    """
    bins = np.floor((frame.t-frame.t.min())/period*nbins).astype(int)
    n = 4
    assert frame.t.max()-frame.t.min() >= n*period
    v = frame.groupby(bins)[field].median().reindex(range(nbins*n)).to_numpy().reshape(n,nbins)
    loss = 100*(1-v/np.nanmedian(v,axis=1)[:,None])
    loss[~np.isfinite(loss)] = -np.inf
    trial_indices = np.array(list(itertools.product(range(nbins),repeat=3)))
    scores = np.broadcast_to(loss[0],(len(trial_indices),nbins)).copy()
    for i in range(1,n):
        shifts = (np.arange(nbins)+trial_indices[:,i-1,None])%nbins
        np.minimum(scores,loss[i][shifts],out=scores)
    best = scores[0].argmax()
    stats = scores.max(axis=1)
    return dict(method=field,bins=nbins,cycles=n,phase=(best+.5)/nbins,
                shallowest_pct=stats[0],as_good=(stats>=stats[0]).sum(),trials=len(stats),
                fraction=np.mean(stats>=stats[0]))


def first_four():
    frame = lc(tess(6975,111,position(6975)))
    tests = [phase_test(frame,f,nbins=b) for b in (28,20,40) for f in ["core","weighted"]]
    print(write_csv(tests,"rotations").to_string(index=False))


def survey():
    audit,events = [],[]
    for n in OTHER:
        pos = position(n)
        g = gaia(n,*pos)
        for s in [6,33,87,111]:
            cube = tess(n,s,pos)
            b = bin_time(lc(cube),36)
            f,p = LombScargle(b.t,b.core).autopower(minimum_frequency=1/15,maximum_frequency=1.5,
                                                     samples_per_peak=40)
            audit.append(dict(Mon=n,sector=s,ra=pos[0],dec=pos[1],near_gaia=g.Source.iloc[0],
                              neighbor_as=g.distance_as.iloc[1],core_e_s=b.core.median(),
                              peak_days=1/f[p.argmax()],power=p.max()))
            if s==111 and n in DIPS:
                for i,c in enumerate(DIPS[n]):
                    e = [str(n)+"-"+str(i+1),s,c,c-.55,c+.55,.095]
                    row,img = localize(cube,e)
                    row.update(check(cube,e))
                    events.append(dict(Mon=n,**row))
    write_csv(audit,"other_sectors")
    d = write_csv(events,"other_dips")
    print(d[["Mon","btjd","core_pct","peak_x","peak_y","dx","dy","min_pct","max_pct"]].round(2))


if __name__ == "__main__":
    first_four()
    survey()
