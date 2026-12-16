"""Replay the red forced photometry after adding or subtracting scaled PSFs in memory.
Reference depth is the bright-neighbor MIT case for full coverage, about 27.3%.
"""

import os
import numpy as np
from scipy.ndimage import map_coordinates
from zpsf import base, filename, targets, fits, Path, read, write
from ground1438 import extract
from shadow1438 import ground
from zpair import examine

test_depth = 0.273
methods = [("nominal", 2, 3.5), ("wings", 2, 2.5), ("linear", 1, 3.5)]
psmean = read(base / "psmean1438.csv")[0]


def flux20(band):
    return 10 ** (0.4 * (20 - float(psmean[band[1] + "MeanPSFMag"])))


def point(profile, x, y, scale=1.0, dx=0.0, dy=0.0):
    # Evaluate detector-sampled template on pixel centers. The product is
    # already convolved with pixel response. Re-normalize after resampling.
    a = map_coordinates(
        profile.astype(float),
        [
            y / scale - dy + (profile.shape[0] - 1) / 2,
            x / scale - dx + (profile.shape[1] - 1) / 2,
        ],
        order=3,
    )
    return a / a.sum()


def original(r):
    return Path(os.environ.get("SCIENCE_STAMPS", "stamps")) / (
        r["filefracday"] + ".fits"
    )


def science(r):
    f = original(r)
    a, h = fits.getdata(f, header=True)
    a = a.astype(float)
    row = examine(r, f)
    y, x = np.indices(a.shape)
    psf = fits.getdata(filename(r["filefracday"], "sciimgdaopsfcent"))
    return (
        a,
        x - row["x"],
        y - row["y"],
        psf,
        10 ** (0.4 * (20 - h["MAGZP"])),
        row["sha"],
    )


def run():
    src = {v["filefracday"]: v for v in targets()}
    t, c = ground()
    rows = []
    for v in t + c:
        r = src[v["filefracday"]]
        a, x, y, psf, scale, sha = science(r)
        flux = flux20(v["filtercode"])
        orig = original(r)
        for name, d, b in methods:
            m, err = extract(orig, d, b, image=a)
            np.testing.assert_allclose(
                [m, err],
                [float(v[name]), float(v[name + "_err"])],
                rtol=1.0e-5,
                atol=1.0e-6,
            )
            for scenario, width, dx, dy in [
                ("center", 1.0, 0.0, 0.0),
                ("soft", 1.15, 0.0, 0.0),
                ("off", 1.0, 0.25, -0.25),
                ("sharp", 0.9, 0.0, 0.0),
            ]:
                delta = point(psf, x, y, width, dx, dy) * test_depth * flux / scale
                faint = extract(orig, d, b, image=a - delta)[0]
                bright = extract(orig, d, b, image=a + delta)[0]
                rows.append(
                    dict(
                        pair=v["pair"],
                        role=v["sample"],
                        f=v["filefracday"],
                        band=v["filtercode"],
                        model=name,
                        scenario=scenario,
                        baseline=m,
                        err=err,
                        expected=flux * test_depth,
                        loss=m - faint,
                        rise=bright - m,
                        eff=(m - faint) / (test_depth * flux),
                        sha=sha,
                    )
                )
    write("zfake_pixels.csv", rows)
    report(rows)


def report(rows):
    out = []
    for model, *_ in methods:
        for case in ["center", "soft", "off", "sharp"]:
            tab = [r for r in rows if r["scenario"] == case and r["model"] == model]
            for band in ["red", "zr", "zi"]:
                a = [v for v in tab if band in ("red", v["band"])]
                t, c = a[: len(a) // 2], a[len(a) // 2 :]
                assert all(v["pair"] == u["pair"] for v, u in zip(t, c))

                def col(group, k):
                    return np.array([float(v[k]) for v in group])

                ft, fc = col(t, "baseline"), col(c, "baseline")
                act = col(t, "loss")
                eff = col(t, "eff")
                w = 1 / (col(t, "err") ** 2 + col(c, "err") ** 2)
                dates, i = np.unique([v["f"][:8] for v in t], return_inverse=True)
                n = len(dates)
                count = np.vstack(
                    [
                        np.ones(n),
                        np.random.default_rng(279).multinomial(
                            n, np.ones(n) / n, 10000
                        ),
                    ]
                )[:, i]
                # Estimate a common fractional depth at the two PS1 fluxes.
                # Use both signs and both visits for the response to reduce
                # dependence of the calibration on a particular measurement.
                response = (act + col(t, "rise") + col(c, "loss") + col(c, "rise")) / (
                    4 * test_depth
                )
                denom = count @ (w * response**2)

                def measured(y):
                    return count @ (w * response * y) / denom

                depth = measured(fc - ft)
                fake = measured(act)
                lost = depth / fake * test_depth
                low, high = np.percentile(lost[1:], [2.5, 97.5])
                row = dict(
                    model=model,
                    scenario=case,
                    band=band,
                    pairs=len(t),
                    dates=n,
                    test=w @ ft / w.sum(),
                    control=w @ fc / w.sum(),
                    median_eff=np.median(eff),
                    min_eff=min(eff),
                    max_eff=max(eff),
                    observed=depth[0],
                    recovered=fake[0],
                    fraction_of_reference=lost[0],
                    lo=low,
                    hi=high,
                )
                out.append(row)
                if band == "red" or (model == "nominal" and case == "center"):
                    print(
                        model,
                        case,
                        band,
                        np.round(
                            [
                                row[k]
                                for k in [
                                    "median_eff",
                                    "min_eff",
                                    "recovered",
                                    "fraction_of_reference",
                                    "lo",
                                    "hi",
                                ]
                            ],
                            3,
                        ),
                    )
    write("zfake_summary.csv", out)


if __name__ == "__main__":
    import sys

    if "--tables" in sys.argv:
        report(read(base / "zfake_pixels.csv"))
    else:
        run()
