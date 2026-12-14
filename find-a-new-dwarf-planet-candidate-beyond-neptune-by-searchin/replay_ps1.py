"""Remeasure the 140 frozen cutouts independently of changing catalog contents.

Pass --fetch to request missing FITS cutouts from the PS1 archive.
With no arguments, look for data in the existing search cache only.
"""
import argparse
import hashlib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from astropy.io import fits
from astropy.time import Time
from ps1 import retrieve
from ps1_motion import sample
from sky import DATA
from verify_ps1 import read


def measure(tag, fetch):
    frames = read(tag, 'frames')
    rows = {float(r['mjd']): r for r in frames}
    paired, expected = {}, {}
    for pair in read(tag, 'pairs'):
        a, b = float(pair['first']), float(pair['last'])
        paired[a], paired[b] = b, a
        expected[a] = [float(pair['forward']), float(pair['reverse'])]
    target = DATA / 'ps1-replay' / tag
    if fetch:
        target.mkdir(exist_ok=True, parents=True)
    cache = list((DATA / 'fink').glob('cone*/' + tag + '-warps')) + [target]
    out = {}
    exact = 0
    for t, row in rows.items():
        name = row['archive_name']
        short = Path(name).name
        if not name.startswith('/rings.v3.skycell/') or not short.endswith('.fits'):
            raise ValueError('unexpected PS1 image identifier')
        file = next((folder / short for folder in cache if (folder / short).is_file()), None)
        if file is None:
            if not fetch:
                raise FileNotFoundError('Missing ' + short + '. Use --fetch to request public cutouts.')
            r = SimpleNamespace(shortname=short, filename=name, pred_ra=float(row['request_ra']),
                                pred_dec=float(row['request_dec']))
            file = retrieve(r, 320, target)
        exact += hashlib.sha256(file.read_bytes()).hexdigest() == row['sha256']
        header = fits.getheader(file)
        start = Time(header['MJD-OBS'], format='mjd', scale=header['TIMESYS'].lower())
        midpoint = start.utc.mjd + header['EXPTIME'] / 172800.
        if abs(midpoint - t) > 1.e-7:
            raise ValueError('wrong epoch ' + short)
        coords = [[float(rows[s][k]) for k in ('pred_ra_deg', 'pred_dec_deg')]
                  for s in [t, paired.get(t, t)]]
        out[t] = sample(file, np.array(coords))[:, 0]
    fixed = np.array([float(r['fixed']) for r in frames])
    flux = np.array([out[t][0] for t in rows])
    diffs = np.array([.5 * (out[a] + out[paired[a]]) - ref for a, ref in expected.items()])
    print(tag, 'identical FITS hashes', exact, '/', len(rows),
          'maximum absolute differences at prediction and for pairs',
          np.max(abs(fixed - flux)), np.max(abs(diffs)))
    np.testing.assert_allclose(flux, fixed, rtol=0., atol=1.e-5)
    np.testing.assert_allclose(diffs, 0., rtol=0., atol=1.e-5)


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--fetch', action='store_true')
    opts = cli.parse_args()
    for obj in ['2025_MA352', '2025_MG352']:
        measure(obj, opts.fetch)
