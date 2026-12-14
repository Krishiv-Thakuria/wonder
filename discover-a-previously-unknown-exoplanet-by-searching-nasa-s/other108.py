"""Independent TESS monitoring of Kepler-484 at the frozen R58 ephemeris."""

from pixel108 import fits, glob, np, P, E, D
from hipqlp import check
from measure import write


def get():
    for f in sorted(glob.glob("*0164721759*llc.fits")):
        a = fits.getdata(f, 1)
        key = "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX"
        t = a["TIME"].astype(float) + 2167
        s = fits.getheader(f)["SECTOR"]
        for col in [key, "SAP_FLUX"]:
            y = a[col].astype(float)
            ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
            if sum(ok) < 100:
                continue
            yield s, col, t[ok], 1e6 * (y[ok] / np.median(y[ok]) - 1)


def main():
    rows = []
    for s, col, t, y in get():
        for label, p, e, d in [
            ("b", 10.04556377, 129.09371, 3.2027 / 24),
            ("test", P, E, D),
        ]:
            mask = np.ones(len(t), bool)
            if label == "test":
                mask &= (
                    abs(
                        (t - 129.09371 + 10.04556377 / 2) % 10.04556377
                        - 10.04556377 / 2
                    )
                    > 0.135
                )
            q = check(t[mask], y[mask], p, e, d)
            if not len(q):
                continue
            alt = [
                check(t[mask], y[mask], p, e + off, d)
                for off in np.arange(-10, 10, 0.1)
                if abs(off) > 0.6
            ]
            null = [v for a in alt for n, v in a]
            scale = 1.4826 * np.median(abs(np.array(null) - np.median(null)))
            for n, dep in q:
                rows.append(
                    dict(
                        sector=s,
                        product=col,
                        label=label,
                        cycle=n,
                        ppm=dep,
                        scale=scale,
                    )
                )
            if label == "test":
                print(s, col, q.round(1), "scale", round(scale, 1))
    for name in ["test", "b"]:
        for raw in [True, False]:
            a = np.array(
                [
                    [r["ppm"], r["scale"]]
                    for r in rows
                    if r["label"] == name and (r["product"] == "SAP_FLUX") == raw
                ]
            )
            if len(a):
                w = a[:, 1] ** -2
                print(
                    name,
                    raw,
                    len(a),
                    sum(a[:, 0] > 0),
                    np.round([np.average(a[:, 0], weights=w), 1 / np.sqrt(w.sum())], 1),
                )
    if rows:
        write("other108.csv", rows)


if __name__ == "__main__":
    main()
