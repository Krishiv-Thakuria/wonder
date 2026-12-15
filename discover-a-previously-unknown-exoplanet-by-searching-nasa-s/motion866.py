"""Estimate where flux is lost from differential centroids near EPIC 211825866."""

from companions import product
from astropy.wcs import WCS
from astropy.io import fits
from subtract866 import forecast, read, base, write, clock, np
import sys, hashlib
from pathlib import Path


def extract(name):
    product(name)
    expected = (
        next(r["sha256"] for r in read("tessepochs.csv") if r["file"] == name)
        if Path("tessepochs.csv").exists()
        else None
    )
    sha = hashlib.sha256(Path(name).read_bytes()).hexdigest()
    if expected:
        assert expected == sha
    with fits.open(name) as hd:
        hb = hd[2].header
        w = WCS(hb)
        ref = (
            np.array([hb["CRVAL1P"], hb["CRVAL2P"]])
            + w.wcs.crpix
            - np.array([hb["CRPIX1P"], hb["CRPIX2P"]])
        )
        assert np.allclose([hb["CDELT1P"], hb["CDELT2P"]], 1)
        fields = [
            "TIME",
            "SAP_FLUX",
            "MOM_CENTR1",
            "MOM_CENTR2",
            "POS_CORR1",
            "POS_CORR2",
        ]
        a = hd[1].data
        v = np.column_stack([a[k] for k in fields]).astype(float)
        v = v[(a["QUALITY"] == 0) & np.isfinite(v).all(1)]
        sec = hd[0].header["SECTOR"]
    # Convert brightness-weighted positions to local east/north in arcseconds.
    raw = (v[:, 2:4] - ref) @ w.pixel_scale_matrix.T * 3600
    corrected = (v[:, 2:4] - ref - v[:, 4:6]) @ w.pixel_scale_matrix.T * 3600
    return sec, v[:, 0], v[:, 1], raw, corrected, sha


def measurement(g):
    target, trial = forecast()
    bp, be = clock(g)
    rows = []
    files = []
    for f in target["tess"].split():
        s, t, flux, raw, corr, sha = extract(f)
        files.append(dict(sector=s, file=f, sha256=sha))
        # TESS minima in phase866.csv are not exactly at the Gaia extrapolation.
        for label, phase in [("deeper", -0.035), ("shallower", 0.465)]:
            for n in np.unique(np.rint((t - be) / bp - phase)):
                center = be + (n + phase) * bp
                x = (t - center) / bp
                mid = abs(x) < 0.020
                left = (x > -0.135) & (x < -0.08)
                right = (x < 0.135) & (x > 0.08)
                if min(mid.sum(), left.sum(), right.sum()) < 16:
                    continue
                a = np.column_stack([flux, raw, corr])
                frac = (x[mid].mean() - x[left].mean()) / (
                    x[right].mean() - x[left].mean()
                )
                off = (1 - frac) * a[left].mean(0) + frac * a[right].mean(0)
                on = a[mid].mean(0)
                r = dict(sector=s, event=label, btjd=center, depth=1 - on[0] / off[0])
                # Signed first moment of light lost, normalized by total baseline flux.
                # Aggregate the moments across events before dividing by total lost light.
                for j, name in enumerate(
                    ("east", "north", "east_corrected", "north_corrected")
                ):
                    r["base_" + name] = off[1 + j]
                    r["lost_" + name] = off[1 + j] - on[1 + j] * on[0] / off[0]
                rows.append(r)
    write("motion866.csv", rows)
    write("files866.csv", files)
    return rows


def report(rows):
    for label in ["deeper", "shallower"]:
        for s in ["44", "45", "46", "all"]:
            events = [
                v
                for v in rows
                if v["event"] == label and (s == "all" or str(v["sector"]) == s)
            ]
            a = np.array(
                [
                    [
                        float(v[k])
                        for k in (
                            "depth",
                            "lost_east",
                            "lost_north",
                            "lost_east_corrected",
                            "lost_north_corrected",
                        )
                    ]
                    for v in events
                ]
            )
            pos = a[:, 1:].mean(axis=0) / a[:, 0].mean()
            se = (
                (a[:, 1:] - a[:, 0, None] * pos).std(ddof=1, axis=0)
                / np.sqrt(len(a))
                / a[:, 0].mean()
            )
            print(
                label,
                s,
                len(a),
                round(100 * a[:, 0].mean(), 2),
                pos.round(2),
                se.round(2),
            )


if __name__ == "__main__":
    report(
        read(base / "motion866.csv")
        if "--offline" in sys.argv
        else measurement(read(base / "gaia866.csv")[0])
    )
