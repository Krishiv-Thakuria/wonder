"""Export derived measurements for an audit without a new live catalog query."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
from ps1_motion import lookup
from ps1_nights import get
from fink_decams import ROOT, three_model

dest = Path('measurements')


def export(tag):
    folder = next(ROOT.glob('cone*/' + tag + '-warps'))
    model = three_model(folder.parent, tag)
    d, off = lookup(folder)
    pos, cov, _ = model.predict(d.mjd.to_numpy(), 'F51')
    d['pred_ra_deg'], d['pred_dec_deg'] = pos.T
    d['sigma_major_arcsec'] = np.linalg.eigvalsh(cov)[:, 1]**.5
    d['sha256'] = [hashlib.sha256(f.read_bytes()).hexdigest() for f in d.file]
    d['file'] = [f.name for f in d.file]
    d['object'] = tag
    rows, z = [], []
    for part, req in [('images', 'requested'), ('remaining', 'more-requests')]:
        meta = pd.read_csv(folder / (req + '.csv'))
        b, values, offsets = get(folder, part)
        np.testing.assert_allclose(off, offsets)
        b['part'] = part
        rows.append(b[['mjd', 'part', 'fixed']])
        z.extend(values)
        info = meta.set_index('shortname')
        for source, name in [('pred_ra', 'request_ra'), ('pred_dec', 'request_dec'),
                             ('filename', 'archive_name')]:
            q = d.file.map(info[source])
            d[name] = q if name not in d else d[name].fillna(q)
    b = pd.concat(rows, ignore_index=True)
    match = np.abs(d.mjd.to_numpy()[:, None] - b.mjd.to_numpy()) < 1.e-7
    assert (match.sum(axis=1) == 1).all() and d.archive_name.notna().all()
    ids = match.argmax(axis=1)
    z = np.asarray(z)[ids]
    d['part'] = b.part.to_numpy()[ids]
    d['fixed'] = z[:, 0]
    d = d.drop(columns='file')
    assert d.archive_name.str.startswith('/rings.v3.skycell/').all()
    d.to_csv(dest / (tag + '-frames.csv'), float_format='%.12f', index=False)
    pairs = pd.read_csv(folder / 'endpoint-pairs.csv')
    speed = pd.read_csv(folder / 'speed-nights.csv')
    pairs = pairs.merge(speed[['day', 'static']], on='day', how='left')
    pairs.to_csv(dest / (tag + '-pairs.csv'), index=False, float_format='%.12f')
    control = np.load(folder / 'endpoint-control.npz')
    np.testing.assert_allclose(control['off'], off)
    delta = control['diff']
    np.testing.assert_allclose(pairs.difference, delta[:, 0])
    for name, records, values in [('fixed', d, z), ('motion', pairs, delta)]:
        days = records.day.to_numpy()
        columns = {'east': off[:, 0], 'north': off[:, 1]}
        for day in np.unique(days):
            x = values[days == day]
            count = np.isfinite(x).sum(axis=0)
            columns[str(day)] = np.divide(np.nansum(x, axis=0), count, where=count > 0,
                                          out=np.full(len(off), np.nan))
        pd.DataFrame(columns).to_csv(dest / (tag + '-' + name + '.csv'),
                                     index=False, float_format='%.8g')
    profile = pd.read_csv(folder / 'speed-profiles.csv')
    profile.to_csv(dest / (tag + '-speed.csv'), float_format='%.9g', index=False)
    print(tag, len(d), 'exposures', len(pairs), 'endpoint pairs')


if __name__ == '__main__':
    dest.mkdir(exist_ok=True)
    for target in ['2025_MA352', '2025_MG352']:
        export(target)
