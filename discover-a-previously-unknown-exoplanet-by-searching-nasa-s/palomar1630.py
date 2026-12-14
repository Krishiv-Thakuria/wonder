"""Paired fluxes of the close faint star and seven equally distant comparison positions."""

from halo6257 import phot, np, csv, Path, write
from astropy.time import Time

base = Path(__file__).parent
stars = list(csv.DictReader((base / "surroundings1630.csv").open()))[:2]


def positions(w, t):
    years = Time(2457000 + t, format="jd", scale="tdb").jyear - 2016
    ra, dec, ua, ud = np.array(
        [[float(r[q]) for q in ["ra", "dec", "pmra", "pmdec"]] for r in stars]
    ).T
    x, y = w.all_world2pix(
        ra + years * ua / (3.6e6 * np.cos(np.radians(dec))), dec + years * ud / 3.6e6, 0
    )
    return x[0], y[0], x[1] - x[0], y[1] - y[0]


def run():
    pairs = list(csv.DictReader(open("pairs1630.csv")))
    allrows = []
    for inner, beta in [(5.5, 3.0), (6.3, 3.0), (5.5, 2.25)]:
        for r in pairs:
            allrows.append(phot(r, inner, beta, positions, outer=15.5))
    write("ground1630.csv", allrows)


def combine():
    data = list(csv.DictReader(open("ground1630.csv")))
    out = []
    for mode in sorted({(r["inner"], r["beta"]) for r in data}):
        sub = [r for r in data if (r["inner"], r["beta"]) == mode]
        for band in ["zr", "zg", "zi", "red"]:
            for window in [58, 38]:
                pairs = []
                for r, c in zip(sub[::2], sub[1::2]):
                    assert (
                        r["pair"] == c["pair"]
                        and r["role"] == "test"
                        and c["role"] == "control"
                    )
                    if r["filtercode"] != band and not (
                        band == "red" and r["filtercode"] in ("zr", "zi")
                    ):
                        continue
                    if max(abs(float(r["dt"])), abs(float(r["old"]))) > window:
                        continue
                    pairs.append((r, c))
                if len(pairs) < 2:
                    continue
                flux = np.array(
                    [
                        [[float(r["flux" + str(j)]) for j in range(8)] for r in pair]
                        for pair in pairs
                    ]
                )
                variance = np.array(
                    [sum(float(r["sigma"]) ** 2 for r in pair) for pair in pairs]
                )
                # Keep a paired covariance by resampling complete nights of test and matched control.
                nights, idx = np.unique(
                    [r["filefracday"][:8] for r, c in pairs], return_inverse=True
                )
                rng = np.random.default_rng(317593874)
                counts = rng.multinomial(
                    len(nights), np.ones(len(nights)) / len(nights), size=10000
                )
                weights = np.vstack([np.ones(len(pairs)), counts[:, idx]]) / variance
                weights /= weights.sum(axis=1, keepdims=True)
                test = weights @ flux[:, 0, 0]
                ref = weights @ flux[:, 1, 0]
                ratio = 1 - test / ref
                ci = np.percentile(ratio[1:], [2.5, 97.5])
                other = weights[0] @ (flux[:, 1, 1:] - flux[:, 0, 1:])
                row = dict(
                    inner=mode[0],
                    beta=mode[1],
                    band=band,
                    minutes=window,
                    pairs=len(pairs),
                    nights=len(nights),
                    test=test[0],
                    reference=ref[0],
                    loss=ratio[0],
                    low=ci[0],
                    high=ci[1],
                    bad_den=sum(ref[1:] <= 0),
                    median_difference=np.median(flux[:, 1, 0] - flux[:, 0, 0]),
                    max_other=abs(other).max(),
                    largest_weight=weights[0].max(),
                )
                out.append(row)
                print(
                    *list(row.values())[:6],
                    *[round(float(v), 3) for v in list(row.values())[6:]],
                )
    write("paired1630.csv", out)


if __name__ == "__main__":
    import sys

    if "--offline" not in sys.argv:
        run()
    combine()
