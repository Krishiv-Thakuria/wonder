"""Reconstruct R23's coarse-grid fingerprint, then stress-test the outline. No locations emitted."""
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import numpy as np
from rasterio.io import MemoryFile
from scipy import ndimage as ndi

URL = ('https://gsi.geodata.gov.ie/downloads/Marine/Data/Downloads/2013/CV13_02/'
       'BY_CV13_02_Cork_5m_U29N_LAT_TIFF_Inshore_Ireland.zip')
SHA = '02927838cc9b0c2b990fde8c2a38f45ce3bc5b9e789bf294859eaa265fa0c60b'


def get_grid():
    path = Path('cache/GRID_URL')
    path.parent.mkdir(exist_ok=True)
    if not path.exists():
        tmp = path.with_suffix('.part')
        with urlopen(URL, timeout=120) as source, tmp.open('wb') as out:
            while block := source.read(1024 * 1024):
                out.write(block)
                if out.tell() > 150_000_000:
                    raise ValueError('Unexpected download length')
        with tmp.open('rb') as f:
            if hashlib.file_digest(f, 'sha256').hexdigest() != SHA:
                raise ValueError('Grid changed')
        tmp.replace(path)
    with path.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != SHA:
            raise ValueError('Check cached archive')
    return path


def footprint(points):
    # Extremal projections along every cell pair include every convex hull edge.
    i, j = np.triu_indices(len(points), k=1)
    v = points[i] - points[j]
    angles = np.unique(np.arctan2(v[:, 1], v[:, 0]) % (np.pi / 2))
    rot = np.array([np.cos(angles), np.sin(angles)])
    proj = points @ rot
    ortho = points @ (rot[::-1] * [[-1], [1]])
    spans = np.array([np.ptp(proj, axis=0), np.ptp(ortho, axis=0)])
    k = np.argmin(np.prod(spans, axis=0))
    mid = np.array([proj[:, k].min() + proj[:, k].max(),
                    ortho[:, k].min() + ortho[:, k].max()]) / 2
    center = np.array([rot[:, k], [-rot[1,k], rot[0,k]]]).T @ mid
    return np.sort(spans[:, k] + 1)[::-1] * 5, center


def scan(z):
    valid = (z > -500) & (z < -.2)
    z[~valid] = 0
    weight = ndi.uniform_filter(valid.astype('f'), 9, mode='constant')
    hp = z - ndi.uniform_filter(z, 9, mode='constant') / np.maximum(weight, .001)
    core = valid & (weight > .72) & (hp > .32)
    core &= ndi.uniform_filter(valid.astype('f'), 3, mode='constant') >= .78
    labels, n = ndi.label(core, np.ones((3,3)))
    peaks = np.unique(labels[(hp >= 3.32) & (hp <= 3.34) & core])
    objects = ndi.find_objects(labels)
    matches = []
    for index in peaks:
        box = objects[index-1]
        mask = labels[box] == index
        if not 10 <= mask.sum() <= 120:
            continue
        relief = float(hp[box][mask].max())
        depth = float(-np.median(z[box][mask]))
        if abs(relief-3.33) > .01 or abs(depth-53.3) > .1:
            continue
        dims, mid = footprint(np.argwhere(mask))
        if np.allclose(dims, [88.8, 28.7], atol=.15):
            y, x = np.round(mid + [a.start for a in box]).astype(int)
            crop = z[y-50:y+51, x-50:x+51].astype(float)
            crop[crop == 0] = np.nan
            matches.append((crop, dict(depth=depth, highpass=relief, dimensions=dims.tolist())))
    return int(valid.sum()), matches


def sensitivity(z):
    y, x = np.indices(z.shape) * 5. - 250
    radius = np.hypot(x,y)
    design = np.dstack((np.ones_like(x), x, y))
    rows = []
    for lo, hi in [(60,100), (90,150), (120,200)]:
        use = (radius > lo) & (radius < hi) & np.isfinite(z)
        for method in ['ols', 'clipped']:
            keep = use.copy()
            for _ in range(1 if method == 'ols' else 4):
                coeff = np.linalg.lstsq(design[keep], z[keep], rcond=None)[0]
                h = z - design @ coeff
                err = h[keep]
                center = np.median(err)
                mad = np.median(abs(err-center))
                keep = use & (abs(h-center) <= 3 * 1.4826 * mad)
            for t in [1., 1.5, 2., 3.]:
                label, n = ndi.label((radius < 70) & (h >= t), np.ones((3,3)))
                if not n:
                    raise ValueError('No patch')
                patch = label == np.bincount(label.ravel())[1:].argmax()+1
                pts = np.column_stack([x[patch], y[patch]])
                _, _, vh = np.linalg.svd(pts-pts.mean(0), full_matrices=False)
                spans = np.ptp(pts @ vh.T, axis=0) + 5
                rows.append(dict(annulus=[lo,hi], fit=method, threshold=t,
                                 cells=len(pts), spans=np.round(spans,2).tolist(),
                                 peak=round(float(h[patch].max()),3),
                                 touches_boundary=bool(radius[patch].max() >= 70-5*np.sqrt(2))))
    return rows


def main():
    count = 0
    matches = []
    with ZipFile(get_grid()) as archive:
        grids = [f for f in archive.namelist() if f.endswith('.tif')]
        for name in grids:
            with MemoryFile(archive.read(name)) as mem, mem.open() as ds:
                assert ds.res == (5,5)
                cells, found = scan(ds.read(1, out_dtype='float32'))
                count += cells
                matches.extend(found)
    print('Sheets, valid pixels, matches:', len(grids), count, len(matches), flush=True)
    if len(matches) != 1:
        raise ValueError('Ambiguous match')
    z, obs = matches[0]
    report = dict(sheets=len(grids), valid_cells=count, matches=len(matches),
                  fingerprint=obs, sensitivity=sensitivity(z))
    print(json.dumps(report, indent=2))
    Path('audit.json').write_text(json.dumps(report, indent=2)+'\n')


if __name__ == '__main__':
    main()
