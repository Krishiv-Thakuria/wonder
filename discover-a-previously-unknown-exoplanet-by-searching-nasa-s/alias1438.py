"""Check whether TIC 258830104 has a repeating 0.820555-day eclipse outside its large eclipses."""

from companions import product
from match_clocks import table, base, write
from astropy.io import fits
import numpy as np


def events():
    candidate = next(table(base / "physical1438.csv"))
    P, E = float(candidate["period"]), float(candidate["btjd400"])
    out = []
    for name in (base / "alias1438.txt").read_text().splitlines():
        f = product(name)
        with fits.open(f) as hd:
            s = hd[0].header["SECTOR"]
            a = hd[1].data
            t = a["TIME"].astype(float)
            y = np.column_stack(
                [a[k].astype(float) for k in ["PDCSAP_FLUX", "SAP_FLUX"]]
            )
            valid = (a["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(y).all(1)
            y = 1e6 * (y / np.median(y[valid], axis=0) - 1)
        for label, p, e in [
            ("pipeline", 0.820555, 3434.34),
            ("third", P / 3, E),
            ("candidate", P, E),
        ]:
            for n in np.unique(np.rint((t[valid] - e) / p).astype(int)):
                c = e + n * p
                x = (t - c) * 24 / 0.580184
                good = valid & (abs(x) < 2.2)
                if (
                    min(
                        sum(good & (x < -0.75)),
                        sum(good & (x > 0.75)),
                        sum(good & (abs(x) < 0.4)),
                    )
                    < 9
                ):
                    continue
                # Leave 3.36 h around the centers of both deep eclipses. Fit local curvature outside.
                eb = 1.06526 / 2
                sep = abs((c - 3286.35 + eb / 2) % eb - eb / 2)
                u = x[good]
                h = -np.clip((0.5 - abs(u)) / 0.356, 0, 1)
                X = np.column_stack((np.ones_like(u), u, u * u, h))
                Y = y[good]
                keep = np.ones_like(u, bool)
                for _ in range(3):
                    fit = np.linalg.lstsq(X[keep], Y[keep], rcond=None)[0]
                    resid = Y - X @ fit
                    scale = np.maximum(1, 1.4826 * np.median(abs(resid[keep]), axis=0))
                    keep &= (abs(resid) < 6 * scale).all(1)
                if keep.sum() < 0.85 * len(keep):
                    continue
                out.append(
                    dict(
                        sector=s,
                        clock=label,
                        center=c,
                        binary_hours=sep * 24,
                        clear=int(sep > 0.14),
                        corr=fit[-1, 0],
                        raw=fit[-1, 1],
                        used=sum(keep),
                    )
                )
    write("alias_events1438.csv", out)
    return out


def report(data):
    summary = []
    for label in ["pipeline", "third", "candidate"]:
        for scope in ["s78", "other", "all"]:
            a = [
                r
                for r in data
                if r["clock"] == label
                and (scope == "all" or (r["sector"] == 78) == (scope == "s78"))
            ]
            b = [r for r in a if r["clear"]]
            if len(b) < 2:
                continue
            v = dict(
                clock=label,
                subset=scope,
                total=len(a),
                clear=len(b),
                sectors=len(set(r["sector"] for r in b)),
            )
            for q in ["corr", "raw"]:
                z = np.array([r[q] for r in b])
                v.update(
                    {
                        q: z.mean(),
                        q + "_se": np.std(z, ddof=1) / np.sqrt(len(z)),
                        q + "_median": np.median(z),
                        q + "_positive": sum(z > 0),
                    }
                )
            print(
                label,
                scope,
                len(a),
                len(b),
                round(v["corr"]),
                round(v["corr_se"]),
                round(v["raw"]),
                round(v["raw_se"]),
            )
            summary.append(v)
    write("alias_summary1438.csv", summary)


if __name__ == "__main__":
    report(events())
