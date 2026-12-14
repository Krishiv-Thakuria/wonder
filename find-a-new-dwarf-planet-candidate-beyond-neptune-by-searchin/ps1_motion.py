"""Within-night motion by swapping endpoint predictions at fixed sky coordinates."""
import warnings
import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
from fink_decams import three_model, ROOT
from ps1_measure import filtered
from pixels import unproject, project, mad
from ps1_nights import get, average


def lookup(folder):
    rows = []
    for part, requests in [('images', 'requested'), ('remaining', 'more-requests')]:
        data, _, off = get(folder, part)
        epochs = data.loc[data.fixed.notna(), 'mjd'].to_numpy()
        for r in pd.read_csv(folder / (requests + '.csv')).itertuples():
            file = folder / r.shortname
            if not file.exists():
                continue
            h = fits.getheader(file)
            t = Time(h['MJD-OBS'], format='mjd', scale=h['TIMESYS'].lower()).utc.mjd
            t += h['EXPTIME'] / 172800.
            if np.any(abs(epochs - t) < 1.e-7):
                rows.append(dict(file=file, band=r.filter, mjd=t, day=int(t)))
    rows = pd.DataFrame(rows).sort_values('mjd').reset_index(drop=True)
    assert rows.mjd.round(5).is_unique
    return rows, off


def sample(file, sky):
    im, h = fits.getdata(file, header=True)
    sig = np.clip(h.get('CHIP.SEEING', 5) / 2.355, 1.25, 4.)
    field, good, _ = filtered(im, sig)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', FITSFixedWarning)
        pix = WCS(h, naxis=2).all_world2pix(sky, 0).T[::-1]
    z = map_coordinates(field, pix, order=1)
    z[map_coordinates(good.astype(float), pix, order=1) < .999] = np.nan
    return np.clip(z, -4., 4.).reshape(2, -1)


def test(tag):
    folder = next(ROOT.glob('cone*/' + tag + '-warps'))
    d, off = lookup(folder)
    model = three_model(folder.parent, tag)
    pos = model.predict(d.mjd.to_numpy(), 'F51')[0]
    pairs, diff = [], []
    for day, g in d.groupby('day'):
        if len(g) < 2:
            continue
        a, b = g.index[0], g.index[-1]
        sep = np.linalg.norm(project(pos[[b]], pos[a]))
        # Same two sets of sky positions and same two images for both orders.
        sky = np.vstack([unproject(off, pos[i]) for i in (a, b)])
        first = sample(d.file[a], sky)
        last = sample(d.file[b], sky)
        forward = .5 * (first[0] + last[1])
        reverse = .5 * (first[1] + last[0])
        delta = forward - reverse
        if not np.isfinite(delta[0]):
            continue
        pairs.append(dict(day=day, first=d.mjd[a], last=d.mjd[b],
                          filters=d.band[a] + d.band[b], arcsec=sep,
                          same=d.band[a] == d.band[b], forward=forward[0],
                          reverse=reverse[0], difference=delta[0]))
        diff.append(delta)
    p = pd.DataFrame(pairs)
    p.to_csv(folder / 'endpoint-pairs.csv', index=False)
    z = np.array(diff)
    np.savez_compressed(folder / 'endpoint-control.npz', diff=z, off=off)
    for name, keep in [('all', p.arcsec > 0), ('same filter', p.same),
                       ('>=0.5 arcsec', p.arcsec >= .5), ('>=1 arcsec', p.arcsec >= 1.)]:
        x = z[keep]
        if len(x) < 2:
            continue
        s = average(x)
        valid = np.isfinite(x).sum(axis=0) >= .8 * len(x)
        ctrl = s[1:][valid[1:]]
        scale = mad(ctrl)
        print(tag, name, 'n', len(x), 'positive', sum(x[:, 0] > 0),
              'forward', round(p.forward[keep].mean(), 3),
              'swapped', round(p.reverse[keep].mean(), 3),
              'delta', round(s[0], 3),
              'score', round((s[0] - np.median(ctrl)) / scale, 3),
              'as high', sum(ctrl >= s[0]), '/', len(ctrl))


if __name__ == '__main__':
    for obj in ['2025_MA352', '2025_MG352']:
        test(obj)
