"""Can broad phase variations explain the short TESS dip on EPIC 210463428?"""

from tesspredict import extraction, sector
from scan109 import contrast
from beatlist import read, write
from astropy.timeseries import LombScargle
from pathlib import Path
import numpy as np, sys


def waves(t, y, good, p, nmax):
    # No sine terms with periods shorter than (P/2)/nmax.
    phi = (t - t[0]) * 4 * np.pi / p
    terms = [np.ones_like(t), t - t.mean()]
    for j in range(1, nmax + 1):
        terms.extend((np.sin(j * phi), np.cos(j * phi)))
    x = np.column_stack(terms)
    return x @ np.linalg.lstsq(x[good], y[good], rcond=None)[0]


def run():
    k = "210463428"
    host = next(v for v in read("backhosts.csv") if v["epic"] == k)
    folder = Path("backscan") / k
    if "--fetch" in sys.argv:
        from compact109 import cache, collect
        from backrun import run_one

        cache.mkdir(exist_ok=True)
        for f in host["tess"].split():
            collect(f)
        run_one(host, folder.parent)
    forecasts = [r for r in read(folder / "pred.csv") if r["rank"] == "1"]
    write("waveclocks.csv", forecasts)
    events = read(folder / "ev.csv")
    results = []
    planet = forecasts[0]
    assert planet["sign"] == "1"
    p, e, d = [float(planet[c]) for c in ("period", "epoch", "width")]
    spec = []
    profiles = []
    extra = []
    for f in host["tess"].split():
        s = sector(f)
        t, y = extraction(f, host, False)
        freq, power = LombScargle(t, y[:, 0]).autopower(
            minimum_frequency=0.15, maximum_frequency=15, samples_per_peak=12
        )
        j = np.argmax(power)
        avoid = abs((t - e + p / 2) % p - p / 2) > 1.8 * d
        freq2, power2 = LombScargle(t[avoid], y[avoid, 0]).autopower(
            minimum_frequency=0.15, maximum_frequency=15, samples_per_peak=12
        )
        j2 = np.argmax(power2)
        spec.append(
            dict(
                sector=s,
                f=f,
                n=len(t),
                outside=int(sum(avoid)),
                period=1 / freq[j],
                power=power[j],
                ratio=p * freq[j],
                outside_p=1 / freq2[j2],
                outside_power=power2[j2],
                outside_ratio=p * freq2[j2],
            )
        )
        rows = [
            r for r in events if int(r["sector"]) == s and r["rank"] == r["sign"] == "1"
        ]
        centers = np.array([float(r["center"]) for r in rows])
        z, ok = contrast(t, y, centers, d)
        assert ok.all() and np.allclose(
            z,
            np.array(
                [[float(r[a]) for a in ["corrected_ppm", "raw_ppm"]] for r in rows]
            ).reshape(-1, 2),
            atol=1e-5,
        )
        for mid in centers:
            assert avoid[abs(t - mid) <= 1.64 * d].sum() == 0
        info = [
            dict(sector=s, t=t0, corrected=a, raw=b) for t0, (a, b) in zip(centers, z)
        ]
        for order in [1, 2, 4, 6]:
            model = waves(t, y, avoid, p, order)
            residual, ok = contrast(t, y - model, centers, d)
            for row, a in zip(info, residual):
                row["corrected" + str(order)] = a[0]
                row["raw" + str(order)] = a[1]
        results += info
        x = (t - e + p / 2) % p - p / 2
        for i in range(-120, 120):
            q = (x >= i * p / 240) & (x < (i + 1) * p / 240)
            if not q.any():
                continue
            profiles.append(
                dict(
                    sector=s,
                    hours=(i + 0.5) * p / 10,
                    n=sum(q),
                    used=int(avoid[q].sum()),
                    mean=y[q, 0].mean(),
                    model=model[q, 0].mean(),
                )
            )
        t0 = e + p * (
            np.arange(np.floor((t[0] - e) / p), np.ceil((t[-1] - e) / p)) + 0.5
        )
        a, ok = contrast(t, y, t0, d)
        extra.extend(
            dict(sector=s, t=center, corrected=c, raw=r)
            for center, (c, r) in zip(t0[ok], a[ok])
        )
    write("wavespec.csv", spec)
    write("wave428.csv", results)
    write("waveprofile.csv", profiles)
    write("waveopp.csv", extra)


def summarize():
    for s in read("wavespec.csv"):
        print(
            s["sector"],
            *[
                round(float(s[c]), 4)
                for c in [
                    "period",
                    "ratio",
                    "outside_p",
                    "outside_ratio",
                    "power",
                    "outside_power",
                ]
            ],
        )
    for f in ["wave428.csv", "waveopp.csv"]:
        rows = read(f)
        for h in ["", "1", "2", "4", "6"] if f == "wave428.csv" else [""]:
            x = np.array(
                [[float(r[l + h]) for l in ["corrected", "raw"]] for r in rows]
            )
            print(
                f,
                h or "unmodified",
                len(x),
                sum(x.min(1) > 0),
                np.rint(x.mean(0)),
                np.rint(x.std(0, ddof=1) / np.sqrt(len(x))),
            )


if __name__ == "__main__":
    if "--offline" not in sys.argv:
        run()
    summarize()
