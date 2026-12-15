"""Investigate the K2 prediction of eight TESS dips near Gaia DR3 657014173908523776."""

import sys
from astropy.time import Time
from compact109 import load, cache, collect, read, write, base, sector, np
from scan109 import profile, contrast
from tesspredict import tick, extraction
from gaia_eb import region
from scipy.stats import binned_statistic

sid = "657014173908523776"


def forecast():
    r = next(v for v in read(base / "twohosts.csv") if v["epic"] == "211825866")
    q = next(
        x
        for x in read(base / "driftforecast.csv")
        if x["epic"] == r["epic"] and x["sign"] == "1" and x["rank"] == "1"
    )
    return r, [float(q[k]) for k in ("period", "epoch", "width")]


def clock(g):
    p = 1 / float(g["Freq"])
    e = (
        Time(
            float(g["TimeRef"]) + 2455197.5 + p * float(g["PhaseE1"]),
            format="jd",
            scale="tcb",
        ).tdb.jd
        - 2457000
    )
    return p, e


def phase(t, period, epoch):
    return (t - epoch + period / 2) % period - period / 2


def empirical(t, y, binary, trial, nbin=144):
    # Build the template on nonoverlapping orbits only. Always exclude trial times.
    p, e, d = trial
    outside = abs(phase(t, p, e)) > 2 * d
    bp, be = binary
    ph = phase(t, bp, be) / bp
    group = np.rint((t - be) / bp).astype(int) % 3
    pred = np.empty_like(y)
    for j in range(3):
        use = (group != j) & outside
        for i in range(2):
            median, edges, _ = binned_statistic(
                ph[use], y[use, i], statistic="median", bins=nbin, range=(-0.5, 0.5)
            )
            centers = 0.5 * (edges[1:] + edges[:-1])
            ok = np.isfinite(median)
            assert ok.sum() >= 0.95 * nbin
            pred[group == j, i] = np.interp(
                ph[group == j], centers[ok], median[ok], period=1.0
            )
    return pred


def run(g):
    row, trial = forecast()
    p, e, d = trial
    bp, be = clock(g)
    off_x = (
        (float(g["RA_ICRS"]) - float(row["ra"]))
        * 3600
        * np.cos(np.deg2rad(float(row["dec"])))
    )
    off_y = (float(g["DE_ICRS"]) - float(row["dec"])) * 3600
    print(
        "binary period, separation, predicted ratio", bp, np.hypot(off_x, off_y), p / bp
    )
    cache.mkdir(exist_ok=True)
    summary = []
    events = []
    shape = []
    for f in row["tess"].split():
        collect(f)
        s = sector(f)
        alltime, ally = load(f)
        t, y = extraction(f, row)
        times = np.arange(np.floor(t[0]), t[-1] + tick, tick)
        ph = phase(alltime, bp, be) / bp
        # Locate primary and secondary minima on the full, unmasked light curves.
        fold, edges, _ = binned_statistic(
            ph, ally[:, 0], statistic="median", bins=100, range=(-0.5, 0.5)
        )
        mid = (edges[1:] + edges[:-1]) / 2
        for a, b in zip(mid, fold):
            shape.append(dict(sector=s, phase=a, ppm=b))
        row_info = dict(sector=s)
        for tag, bounds in [
            ("primary", abs(mid) < 0.15),
            ("secondary", abs(mid) > 0.35),
        ]:
            k = np.argmin(np.where(bounds, fold, np.inf))
            row_info[tag + "_phase"] = mid[k]
            row_info[tag + "_ppm"] = fold[k]
        summary.append(row_info)
        # Retain the original masks, sampling, and clipping decisions.
        preds = {}
        select = np.searchsorted(alltime, t)
        assert np.array_equal(alltime[select], t)
        for nbin in (72, 144, 288):
            model = empirical(alltime, ally, (bp, be), trial, nbin)
            preds[str(nbin)] = model[select]
        base_signal = preds["144"]
        assert np.all(np.isfinite(base_signal))
        synthetic = ally.copy()
        synthetic[abs(phase(alltime, p, e)) < 0.5 * d] -= 2500
        # The inserted signal must be exactly absent from the learned template.
        check = empirical(alltime, synthetic, (bp, be), trial)
        assert np.array_equal(check[select], base_signal)
        features = {
            "original": y,
            "template": base_signal,
            **{k: y - v for k, v in preds.items()},
            "injected": synthetic[select] - base_signal,
        }
        stats = {
            k: (profile(t, v, times, d), *contrast(t, v, times, d))
            for k, v in features.items()
        }
        first = (e - times[0]) % p
        j = np.rint(
            (first + np.arange(1 + int((times[-1] - times[0] + tick) / p)) * p) / tick
        ).astype(int)
        for i in j[j < len(times)]:
            if not stats["original"][2][i]:
                continue
            a = dict(sector=s, btjd=times[i], phase=phase(times[i], bp, be) / bp)
            for tag, (z, depth, ok) in stats.items():
                assert ok[i]
                for col, key in enumerate(["corrected", "raw"]):
                    a[tag + "_" + key + "_ppm"] = depth[i, col]
                    a[tag + "_" + key + "_z"] = z[i, col]
            events.append(a)
    write("events866.csv", events)
    write("phase866.csv", shape)
    write("minima866.csv", summary)
    return events, summary


def report(events, summary):
    assert len(events) == 8
    for q in summary:
        print(
            "TESS",
            q["sector"],
            "centers",
            round(float(q["primary_phase"]), 4),
            round(float(q["secondary_phase"]), 4),
            "ppm",
            round(float(q["primary_ppm"])),
            round(float(q["secondary_ppm"])),
        )
    for tag in ("original", "template", "72", "144", "288", "injected"):
        y = np.array(
            [
                [float(r[tag + "_" + k + "_ppm"]) for k in ("corrected", "raw")]
                for r in events
            ]
        )
        z = np.array(
            [
                [float(r[tag + "_" + k + "_z"]) for k in ("corrected", "raw")]
                for r in events
            ]
        )
        score = z.sum(axis=0) / np.sqrt(len(z))
        if tag == "original":
            assert abs(min(score) - 5.1606135721) < 1.0e-6
        print(
            tag,
            "depths",
            np.round(y.mean(0), 1),
            "scores",
            np.round(score, 2),
            "joint",
            sum(z.min(axis=1) > 0),
        )
    for r in events:
        print(
            r["sector"],
            round(float(r["phase"]), 4),
            *[
                round(float(r[tag + "_corrected_ppm"]))
                for tag in ("original", "template", "144")
            ],
        )


if __name__ == "__main__":
    if "--offline" in sys.argv:
        report(read(base / "events866.csv"), read(base / "minima866.csv"))
    else:
        if "--query" in sys.argv:
            r, _ = forecast()
            g = next(
                x
                for x in region(float(r["ra"]), float(r["dec"]))
                if x["Source"].strip() == sid
            )
            write("gaia866.csv", [g])
        else:
            g = read(base / "gaia866.csv")[0]
        report(*run(g))
