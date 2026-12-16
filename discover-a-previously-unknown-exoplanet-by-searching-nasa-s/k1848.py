"""Post-search checks on the 2.47768-day prediction for KIC 9177629."""

from insidesearch import readcurve, np, source, write, exposure, Path
from scipy.stats import median_abs_deviation as mad
import csv, gzip
from astropy.coordinates import SkyCoord

base = Path(__file__).resolve().parent
tic = "9177629"
star = next(r for r in source("insideplan.csv") if r["kic"] == tic)
pred = next(
    r
    for r in source("inside02_pred.csv")
    if r["kic"] == tic and r["sign"] == "1" and r["rank"] == "1"
)
p, e, d = [float(pred[x]) for x in ("p", "e", "width")]
P, E, D = [float(star[x]) for x in ("p", "t", "dur")]
D /= 24


def cross():
    # Keep both the closest sky positions and the closest matches in transit timing.
    with gzip.open(base / "cbeb.csv.gz", "rt") as f:
        eb = list(csv.DictReader(f))
    signals = []
    for r in source("all_raykois.csv"):
        if r["koi_period"] and r["koi_time0bk"]:
            signals.append(
                (
                    r["kepoi_name"],
                    float(r["ra"]),
                    float(r["dec"]),
                    float(r["koi_period"]),
                    float(r["koi_time0bk"]),
                )
            )
    for r in eb:
        q, a = float(r["period"]), float(r["bjd0"]) - 54833
        if q <= 0 or float(r["RA"]) <= 0:
            continue
        signals.append(("EB" + r["#KIC"], float(r["RA"]), float(r["DEC"]), q, a))
        sep = float(r["sep"])
        if 0 < sep < 1:
            signals.append(
                (
                    "EB" + r["#KIC"] + "s",
                    float(r["RA"]),
                    float(r["DEC"]),
                    q,
                    a + sep * q,
                )
            )
    ref = next(a for a in signals if a[0] == "K02522.01")
    theta = (
        SkyCoord(*ref[1:3], unit="deg")
        .separation(
            SkyCoord([a[1] for a in signals], [a[2] for a in signals], unit="deg")
        )
        .arcsec
    )
    test = e + np.arange(-310, 344) * p
    test = test[(test >= 131) & (test <= 1592)]
    check = []
    for (name, ra, dec, period, epoch), dist in zip(signals, theta):
        r = p / period
        m, n = min(
            ((m, n) for m in range(1, 21) for n in (1, max(1, round(m * r)))),
            key=lambda v: abs(v[0] - v[1] / r) / v[0],
        )
        err = abs(m - n / r) / m
        if dist > 180 and err > 0.0002:
            continue
        span = abs((test - epoch + 0.5 * period) % period - 0.5 * period)
        # Chance alignment is frequent for very short periods.
        check.append(
            dict(
                source=name,
                arcsec=dist,
                period=period,
                epoch=epoch,
                m=m,
                n=n,
                relative=err,
                fraction=np.mean(span < d / 2),
                median=np.median(span),
            )
        )
    check.sort(key=lambda v: v["arcsec"])
    write("k1848cross.csv", check)
    print(
        "positions",
        [
            (r["source"], round(r["arcsec"], 1), round(r["fraction"], 3))
            for r in check[:4]
        ],
    )
    print(
        "direct",
        [
            (r["source"], round(r["arcsec"], 1), round(r["fraction"], 3))
            for r in check
            if abs(r["period"] / p - 1) < 0.0002
        ][:8],
    )
    print(
        "harmonics",
        [
            (r["source"], round(r["arcsec"], 1), round(r["fraction"], 3))
            for r in check
            if r["relative"] < 0.0002 and r["fraction"] > 0.5
        ][:8],
    )


def observed():
    for tag in ("train", "check", "confirm"):
        for r in source(f"inside02_{tag}.csv"):
            if r["kic"] != tic:
                continue
            t, y = readcurve(r)
            y = (y / np.median(y, axis=0) - 1) * 1e6
            yield tag, int(r["q"]), t, y


def events(radius, offset=0.0, invert=False):
    per, epoch, width = (P, E, D) if invert else (p, e + p * offset, d)
    Q, F, G = (p, e, d) if invert else (P, E, D)
    for tag, q, t, y in observed():
        if not len(t):
            continue
        # Two full durations either side of a known center, plus a cadence.
        valid = abs((t - F + 0.5 * Q) % Q - 0.5 * Q) > 2 * G + exposure
        for i in range(
            int(np.floor((t[0] - epoch) / per)), int(np.ceil((t[-1] - epoch) / per)) + 1
        ):
            center = epoch + i * per
            a, b = t.searchsorted([center - radius / 24, center + radius / 24])
            m = valid[a:b]
            x = t[a:b][m] - center
            f = y[a:b][m]
            if len(x) < 9 or np.max(np.diff(x)) > 2.2 * exposure:
                continue
            overlap = np.minimum(x + exposure / 2, width / 2) - np.maximum(
                x - exposure / 2, -width / 2
            )
            h = overlap.clip(0, exposure) / exposure
            outside = abs(x) > (width + exposure) * 0.5
            if (
                h.sum() < width / exposure * 0.8
                or min(sum(outside & (x < 0)), sum(outside & (x > 0))) < 3
            ):
                continue
            A = np.c_[np.ones(len(x)), x * 24]
            slope = np.linalg.lstsq(A[outside], f[outside], rcond=None)[0]
            z = A @ slope - f
            # Drop observations with a single large discontinuity in the reference.
            if np.max(abs(z[outside])) > 2500:
                continue
            v = h @ z / (h @ h)
            yield tag, q, i, center, x, z, h, v


def run():
    cross()
    parts = []
    brief = []
    curve = []
    for kind, offset, invert in [
        ("forecast", 0, False),
        ("half", 0.5, False),
        ("known", 0, True),
    ]:
        for radius in [4, 6, 9]:
            group = []
            for tag, q, i, center, x, z, h, v in events(radius, offset, invert):
                group.append(
                    dict(
                        kind=kind,
                        radius=radius,
                        tag=tag,
                        q=q,
                        cycle=i,
                        time=center,
                        corr=v[0],
                        raw=v[1],
                    )
                )
                if radius == 6:
                    for u, (a, b), w in zip(x, z, h):
                        curve.append(
                            dict(
                                kind=kind,
                                tag=tag,
                                q=q,
                                cycle=i,
                                hour=u * 24,
                                corr=a,
                                raw=b,
                                model=w,
                            )
                        )
            parts.extend(group)
            filters = {
                "all": lambda r: True,
                "train": lambda r: r["tag"] == "train",
                "comparison": lambda r: r["tag"] != "train",
                "odd": lambda r: r["cycle"] % 2,
                "even": lambda r: r["cycle"] % 2 == 0,
            }
            for j in range(4):
                filters["season" + str(j)] = lambda r, j=j: r["q"] % 4 == j
            for name, fn in filters.items():
                a = [r for r in group if fn(r)]
                vals = np.array([[r["corr"], r["raw"]] for r in a])
                avg = vals.mean(0)
                err = vals.std(0, ddof=1) / np.sqrt(len(a))
                brief.append(
                    dict(
                        kind=kind,
                        radius=radius,
                        subset=name,
                        n=len(a),
                        corr=avg[0],
                        raw=avg[1],
                        corr_se=err[0],
                        raw_se=err[1],
                    )
                )
                if name == "all" or (radius == 6 and kind == "forecast"):
                    print(
                        kind, radius, name, len(a), np.round(avg, 1), np.round(err, 1)
                    )
    write("k1848events.csv", parts)
    write("k1848summary.csv", brief)
    write("k1848shape.csv", curve)


if __name__ == "__main__":
    run()
