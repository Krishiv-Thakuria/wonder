"""Hold each nightly midpoint fixed. Scale its predicted displacement.

Only use the first and last valid exposures, as in ps1_motion.py. Require
equal coverage across the entire velocity grid, including the controls.
"""
from ps1_motion import lookup, sample
from fink_decams import ROOT, three_model
from pixels import project, unproject
from sky import vec, lonlat
import numpy as np
import pandas as pd


def speed_test(tag, n_boot=20000):
    folder = next(ROOT.glob('cone*/' + tag + '-warps'))
    d, off = lookup(folder)
    model = three_model(folder.parent, tag)
    pos = model.predict(d.mjd.to_numpy(), 'F51')[0]
    grid = np.arange(-50, 51) / 20.
    zero, forward, rev = [np.flatnonzero(grid == k)[0] for k in (0., 1., -1.)]
    rows, curves = [], []
    for day, g in d.groupby('day'):
        if len(g) < 2:
            continue
        a, b = g.index[0], g.index[-1]
        v = vec(*pos[[a, b]].T).mean(axis=0)
        center = np.array(lonlat(v / np.linalg.norm(v)))
        xy = project(pos[[a, b]], center)
        delta = xy[1] - xy[0]
        trial = xy[:, None, None] * grid[None, :, None, None] + off[None, None, :]
        # Both endpoints are evaluated on the same sky grid.
        sky = unproject(trial.reshape(-1, 2), center)
        first = sample(d.file[a], sky)[0].reshape(len(grid), -1)
        last = sample(d.file[b], sky)[1].reshape(len(grid), -1)
        y = .5 * (first + last)
        y[:, ~np.isfinite(y).all(axis=0)] = np.nan
        if not np.isfinite(y[forward, 0]):
            continue
        curves.append(y)
        rows.append(dict(day=day, arcsec=np.linalg.norm(delta),
                         same=d.band[a] == d.band[b], forward=y[forward, 0],
                         static=y[zero, 0], reverse=y[rev, 0]))
    data = pd.DataFrame(rows)
    cube = np.array(curves)
    data.to_csv(folder / 'speed-nights.csv', index=False)
    rng = np.random.default_rng(352)
    profiles = pd.DataFrame({'scale': grid})
    for name, use in [('all', data.arcsec > 0), ('same', data.same),
                      ('half', data.arcsec >= .5), ('one', data.arcsec >= 1.)]:
        x = cube[use]
        n = len(x)
        if n < 2:
            continue
        # Discard comparisons missing over 20% of nights. The same translated
        # positions and nights contribute regardless of the tested speed.
        good = np.isfinite(x[:, 0]).sum(axis=0) >= n * .8
        profile = np.nanmean(x[:, :, good], axis=0)
        y = profile[:, 0]
        ctrls = profile[:, 1:]
        profiles[name] = y
        draws = rng.integers(n, size=(n_boot, n))
        peak = grid[x[draws, :, 0].mean(axis=1).argmax(axis=1)]
        interval = np.quantile(peak, [.025, .5, .975])
        diff = profile[forward] - profile[zero]
        ranks = [sum(ctrls.max(axis=0) >= y.max()), sum(diff[1:] >= diff[0])]
        print(tag, name, n, 'rev/still/fwd', np.round(y[[rev, zero, forward]], 3),
              'best', grid[y.argmax()], 'bootstrap', interval,
              'as high peak, gain', list(map(int, ranks)), 'of', len(diff) - 1, flush=True)
    profiles.to_csv(folder / 'speed-profiles.csv', index=False)


if __name__ == '__main__':
    for obj in ['2025_MA352', '2025_MG352']:
        speed_test(obj)
