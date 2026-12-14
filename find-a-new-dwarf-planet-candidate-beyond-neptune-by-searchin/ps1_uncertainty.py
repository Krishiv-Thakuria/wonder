"""Propagate correlated orbit errors into both orders of the endpoint pairs."""
import argparse
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import map_coordinates
from ps1_measure import filtered
from pixels import project, unproject
from sky import DATA, AS, basis, norm, observer, tdb
from fink_decams import ROOT, three_model

TABLE = Path(__file__).with_name('measurements')


def export(tag, d, path):
    folder = next(ROOT.glob('cone*/' + tag + '-warps'))
    f = three_model(folder.parent, tag)
    times = d.mjd.to_numpy()
    t, o = tdb(times), observer(times, 'F51')
    u, du, _ = f.evaluate(f.state, t, o)
    j = AS * np.einsum('nij,njk->nik', basis(u)[:, :2], du)
    L = np.linalg.cholesky((f.cov + f.cov.T) * .5)
    transform = j @ L
    np.testing.assert_allclose(np.linalg.svd(transform, compute_uv=False)[:, 0],
                               d.sigma_major_arcsec.to_numpy(), rtol=1.e-5)
    # Compare the linear projection with fully integrated perturbations.
    rng = np.random.default_rng(195)
    largest = 0.
    for z in rng.normal(size=(16, 6)):
        v, _, _ = f.evaluate(f.state + L @ z, t, o)
        delta = AS * np.einsum('nij,nj->ni', basis(u)[:, :2], v - u)
        largest = max(largest, norm(delta - transform @ z).max())
    print(tag, 'max linearization difference for 16 draws in arcsec', largest, flush=True)
    keys = [a + str(i + 1) for a in ['east', 'north'] for i in range(6)]
    table = pd.DataFrame(transform.reshape(len(d), 12), columns=keys)
    table.insert(0, 'mjd', times)
    table.to_csv(path, index=False)


def image_pair(row, cache, where, offsets):
    file = Path(row.archive_name).name
    filename = next(p / file for p in cache if (p / file).is_file())
    im, h = fits.getdata(filename, header=True)
    field, good, _ = filtered(im, np.clip(h.get('CHIP.SEEING', 5) / 2.355, 1.25, 4.))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', FITSFixedWarning)
        w = WCS(h, naxis=2)
    ref = [row.pred_ra_deg, row.pred_dec_deg]
    origin, x, y = w.all_world2pix(unproject(np.array([[0., 0.], [1., 0.], [0., 1.]]), ref), 0)
    mat = np.array([x - origin, y - origin])
    base = offsets @ mat + origin
    result = []
    for coord, draws in where:
        shifts = (project(np.array([coord]), ref) + draws) @ mat
        pos = (base[:, None, :] + shifts[None, :, :]).transpose(2, 0, 1)[::-1]
        signal = map_coordinates(field, pos, order=1)
        signal[map_coordinates(good.astype(float), pos, order=1) < .999] = np.nan
        result.append(np.clip(signal, -4., 4.))
    return result[0] - result[1]


def check(tag, save):
    d = pd.read_csv(TABLE / (tag + '-frames.csv'))
    pairs = pd.read_csv(TABLE / (tag + '-pairs.csv'))
    offsets = pd.read_csv(TABLE / (tag + '-motion.csv'))[['east', 'north']].to_numpy()
    path = TABLE / (tag + '-projection.csv')
    if save:
        export(tag, d, path)
    trans = pd.read_csv(path)
    np.testing.assert_allclose(trans.mjd, d.mjd, rtol=0., atol=1.e-8)
    n = 2048
    z = np.random.default_rng(4242).standard_normal((n + 1, 6))
    z[0] = 0.
    shifts = np.einsum('nik,jk->nji', trans.to_numpy()[:, 1:].reshape(len(d), 2, 6), z)
    cache = list(ROOT.glob('cone*/' + tag + '-warps')) + [DATA / 'ps1-replay' / tag]
    target, integrated = [], []
    position = d[['pred_ra_deg', 'pred_dec_deg']].to_numpy()
    for pair in pairs.itertuples():
        a, b = [np.flatnonzero(abs(d.mjd - t) < 1.e-7).item() for t in (pair.first, pair.last)]
        where = [(position[i], shifts[i]) for i in (a, b)]
        diff = .5 * (image_pair(d.iloc[a], cache, where, offsets)
                     - image_pair(d.iloc[b], cache, where, offsets))
        np.testing.assert_allclose(diff[0, 0], pair.difference, rtol=0., atol=2.e-4)
        target.append(diff[0, 1:])
        ok = np.isfinite(diff[:, 1:]).sum(axis=1) >= .8 * n
        avg = np.full(len(diff), np.nan)
        avg[ok] = np.nanmean(diff[ok, 1:], axis=1)
        integrated.append(avg)
    target, integrated = np.array(target), np.array(integrated)
    good = np.isfinite(target).sum(axis=0) >= .8 * len(pairs)
    single = np.nanmean(target[:, good], axis=0)
    use = np.isfinite(integrated).sum(axis=0) >= .8 * len(pairs)
    assert use[0]
    stat = np.nanmean(integrated[:, use], axis=0)
    print(tag, 'draws', len(single), 'positive', sum(single > 0),
          'quantiles', np.quantile(single, [.025, .5, .975]),
          'averaged', stat[0], 'controls as high', sum(stat[1:] >= stat[0]), '/', len(stat) - 1,
          flush=True)


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--export', action='store_true', help='regenerate the saved orbit projections')
    opts = cli.parse_args()
    for obj in ['2025_MA352', '2025_MG352']:
        check(obj, opts.export)
