"""TIC 160191930. Fixed timing, sector controls and alternative positions."""

from motion import loadfile, measure, glob, fits, np, summary
from hipqlp import check
from measure import write

P, E, D = 9.08681824235832, 1362.5173926274047, 0.06


def phot():
    for f in sorted(glob.glob("*0160191930*llc.fits")):
        s = int(f.split("_s0")[1].split("-")[0])
        if s not in {29, 30, 69, 96}:
            continue
        a = fits.getdata(f, 1)
        key = "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX"
        t, y, w = [a[k].astype(float) for k in ["TIME", "SAP_FLUX", key]]
        ok = (a["QUALITY"] == 0) & np.isfinite(t + y + w)
        yield s, t[ok], *[1e6 * (v[ok] / np.median(v[ok]) - 1) for v in (y, w)]


def local():
    return [loadfile(f) for f in sorted(glob.glob("tess*0160191930-*_lc.fits"))]


def main():
    data = local()
    assert len(data) == 6
    q = list(phot())
    assert len(q) == 4
    for method in range(3):
        for shift in [0, P / 2]:
            v = [measure(a, P, E + shift, D, method) for s, a in data]
            v = np.vstack([x for x in v if x.size])
            print("method", method, "shift", shift)
            summary(v)
            if method == 1 and not shift:
                for par in [0, 1]:
                    summary(v[v[:, 0] % 2 == par])
    # Generate one null distribution per sector by moving all expected events
    # together. Preserve window counts so that weighted means remain comparable.
    rng = np.random.default_rng(160191930)
    score = np.zeros((50001, 2))
    n = 0
    for s, t, y, w in q:

        def evaluate(off):
            return np.array([check(t, v, P, E + off, D)[:, 1] for v in (y, w)]).T

        z = evaluate(0)
        print(s, z.round(1), flush=True)
        dist = []
        for off in np.linspace(3 * D, P - 3 * D, 800):
            alt = evaluate(off)
            if len(alt) == len(z):
                dist.append(alt.sum(0))
        print("comparable phases", len(dist))
        score[0] += z.sum(0)
        score[1:] += np.array(dist)[rng.integers(len(dist), size=len(score) - 1)]
        n += len(z)
    score /= n
    print("holdout n, mean, null std", n, score[0], score[1:].std(0))
    print(
        "upper/lower",
        np.sum(score[1:] >= score[0], axis=0),
        np.sum(score[1:] <= -score[0], axis=0),
    )
    print("both >= own thresholds", np.sum((score[1:] >= score[0]).all(1)))


if __name__ == "__main__":
    main()
