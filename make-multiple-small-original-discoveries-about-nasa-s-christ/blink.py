"""Check Mon-21 and Mon-56 at full spatial resolution of public TESS images.

Windows were chosen by inspecting the light curves. No global p-values are implied.
All reported contrast ratios are diluted, relative to the stated local reference.
"""
import argparse

import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.timeseries import LombScargle
from scipy.optimize import least_squares

from common import POSITIONS, OUT, VIZ, asu, gaia, get, members, tess

# name, sector, central, reference before, reference after, window half-width (days)
WINDOWS = {
    21: [("A", 111, 4384.47, 4384.07, 4384.90, .075),
         ("B", 111, 4385.26, 4384.90, 4385.80, .090)],
    56: [("C", 111, 4383.30, 4382.15, 4384.55, .20),
         ("D", 111, 4387.73, 4386.90, 4388.30, .10),
         ("E", 111, 4389.52, 4388.50, 4390.22, .12),
         ("F", 33, 2225.96, 2225.25, 2226.62, .13)]
}


def identity(n):
    ra, dec = POSITIONS[n]
    g = gaia(n, ra, dec)
    m = members().query("Mon == @name", local_dict={"name": str(n)}).iloc[0]
    assert m.Gaia == g.Source[0] and g.distance_as[0] < .3
    vs = asu(get(f"vsx{n}", VIZ + f"?-source=B/vsx/vsx&-c={ra}%20%2B{dec}&-c.rs=6", b"#"))
    tic = asu(get(f"tic{n}", VIZ + f"?-source=IV/39/tic82&-c={ra}%20%2B{dec}&-c.rs=5", b"#"))
    return dict(Mon=n, Gaia=m.Gaia, ra=ra, dec=dec, MASS=m["2MASS"], Seq=m.name,
                TIC=tic.loc[tic.GAIA == m.Gaia, "TIC"].iloc[0], VSX=vs.Name[0],
                VSX_days=vs.Period[0], G=g.Gmag[0], neighbor_as=g.distance_as[1],
                neighbor_G=g.Gmag[1], neighbor_Gaia=g.Source[1])


def lc(cube):
    t, a, r, x, y, w, sky = cube
    i, j = round(x), round(y)
    taper = np.exp(-.5 * (r/.82)**2)
    # Three photometric extractions and a separate background estimate.
    alt_sky = np.median(a[:, (r > 3) & (r < 5)], axis=1)
    return pd.DataFrame(dict(t=t, core=a[:, j, i], weighted=a.reshape(len(t), -1) @ taper.ravel(),
                             aperture=a[:, r <= 1.45].sum(1), annulus=a[:, j, i]-alt_sky, sky=sky))


def bin_time(df, per_day=48):
    return df.groupby(np.floor(df.t*per_day)).median().reset_index(drop=True)


def contrast(t, values, center, before, after, half):
    # Interpolate the flanking medians in time, independently for each pixel.
    sets = [np.abs(t-c) < half for c in (center, before, after)]
    assert min(map(np.sum, sets)) >= 4
    t0, tl, tr = [np.median(t[k]) for k in sets]
    mid, left, right = [np.median(values[k], axis=0) for k in sets]
    ref = ((tr-t0)*left + (t0-tl)*right)/(tr-tl)
    return ref-mid, ref, sets


def localize(cube, event):
    t, a, r, x, y, w, sky = cube
    name, sec, c, l, h, width = event
    diff, ref, sets = contrast(t, a, c, l, h, width)
    i, j = round(x), round(y)
    # Locate the local maximum without defining it to be the target pixel.
    yy, xx = np.indices(diff.shape)
    ypeak, xpeak = np.unravel_index(np.argmax(np.where(r <= 2, diff, -np.inf)), diff.shape)
    # A local centroid is conditional on our choice of the 1.7 pixel radius.
    wt = np.maximum(diff, 0) * (r < 1.7)
    dx, dy = [np.sum(wt * u)/wt.sum() for u in (xx-x, yy-y)]
    far = diff[r > 2.5]
    scatter = 1.4826 * np.median(abs(far - np.median(far)))
    central = diff[j, i]
    measures = lc(cube).drop(columns="t")
    delta, base, _ = contrast(t, measures.to_numpy(), c, l, h, width)
    row = dict(event=name, sector=sec, btjd=c, date_tdb=Time(c+2457000, format="jd", scale="tdb").isot,
               before=l, after=h, halfwidth=width, in_points=sets[0].sum(), pre_points=sets[1].sum(),
               post_points=sets[2].sum(), x=x, y=y, peak_x=xpeak, peak_y=ypeak, dx=dx, dy=dy,
               core_loss_e_s=central, far_scatter_e_s=scatter, far_larger=(far >= central).sum(),
               far_pixels=len(far), sky_delta_e_s=delta[-1])
    row.update({k+"_pct": 100*d/b for k, d, b in zip(measures.columns[:-1], delta[:-1], base[:-1])})
    return row, diff


def model(p, t):
    a, b, d1, c1, s1, d2, c2, s2 = p[:8]
    curve = a + b*(t-4385)
    if len(p) == 9:
        curve += p[8]*(t-4385)**2
    return curve - d1*np.exp(-.5*((t-c1)/s1)**2) - d2*np.exp(-.5*((t-c2)/s2)**2)


def pair_fit(t, values, quadratic=False):
    # Flux in percent of the median. Two troughs on a smooth local baseline.
    p0 = [100., -1., 6., 4384.46, .14, 9., 4385.27, .16]
    lo = [80., -12., 0., 4384.2, .03, 0., 4385., .03]
    hi = [120., 12., 25., 4384.75, .35, 25., 4385.6, .35]
    if quadratic:
        p0 += [0.]
        lo += [-10.]
        hi += [10.]
    return least_squares(lambda p: model(p,t)-values, p0, bounds=(lo, hi), x_scale="jac").x


def pair_sensitivity(series, trials):
    rng = np.random.default_rng(2264)
    rows = []
    for column in ["core", "weighted", "annulus", "aperture"]:
        for curved in [False, True]:
            sub = bin_time(series[series.t.between(4384.0, 4386.1)], 96)
            t = sub.t.to_numpy()
            v = 100 * sub[column].to_numpy()/sub[column].median()
            p = pair_fit(t, v, curved)
            row = dict(flux=column, degree=1+int(curved), t1=p[3], t2=p[6], separation_h=24*(p[6]-p[3]),
                       sigma1_h=24*p[4], sigma2_h=24*p[7], relative_amp1=p[2], relative_amp2=p[5])
            if column == "core":
                # Conditional on these events, baseline and fit. Circular 2-hour residual blocks.
                fit = model(p,t)
                residual = v-fit
                boot = []
                for _ in range(trials):
                    start = rng.integers(len(t), size=(len(t)+7)//8)
                    idx = (start[:,None]+np.arange(8)).ravel()[:len(t)] % len(t)
                    b = pair_fit(t, fit+residual[idx], curved)
                    boot.append(24*(b[6]-b[3]))
                row["p025_h"], row["p975_h"] = np.percentile(boot, [2.5,97.5])
            rows.append(row)
    return pd.DataFrame(rows)


def write_csv(rows, name):
    df = pd.DataFrame(rows)
    df.to_csv(OUT / (name+".csv"), index=False, float_format="%.7f")
    return df


def main(trials):
    ids, audit, events = [], [], []
    for n in (21,56):
        ids.append(identity(n))
        for sector in (6,33,87,111):
            cube = tess(n, sector)
            frame = lc(cube)
            b = bin_time(frame)
            # Sector 87 has no recognizable Mon-56 PSF and negligible net central signal.
            use = frame.core.median() > 10
            row = dict(Mon=n, sector=sector, n=len(frame), first=frame.t.min(), last=frame.t.max(),
                       median_core_e_s=frame.core.median(), usable=use)
            if use:
                f, power = LombScargle(b.t,b.core).autopower(
                    minimum_frequency=1/12, maximum_frequency=2, samples_per_peak=100)
                row.update(peak_days=1/f[np.argmax(power)], power=power.max())
                for entry in WINDOWS[n]:
                    if entry[1] == sector:
                        result, _ = localize(cube,entry)
                        events.append(dict(Mon=n, **result))
            audit.append(row)
            if sector == 111 and n == 21:
                fit = pair_sensitivity(frame,trials)
                write_csv(fit, "pair")
                print(fit.round(3).to_string(index=False))
    write_csv(ids, "identities")
    print(write_csv(audit, "sectors").round(4).to_string(index=False))
    df = write_csv(events, "events")
    print(df[["Mon","event","core_pct","weighted_pct","annulus_pct","dx","dy"]].round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--trials", type=int, default=2000)
    main(parser.parse_args().trials)
