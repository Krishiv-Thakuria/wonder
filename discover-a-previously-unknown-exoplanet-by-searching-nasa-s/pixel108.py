"""Independent pixel test of the frozen R58 discovery prediction."""

from astropy.io import fits
import numpy as np, glob

P, E, D = 108.066094, 832.07833, 5.04 / 24


def read(skip=0):
    for name in sorted(glob.glob("kplr009573539-*_lpd-targ.fits.gz")):
        with fits.open(name) as h:
            a = h[1].data
            mask = (h[2].data & 2) > 0
            y, x = np.where(mask)
            r2 = (x + 1 - h[2].header["CRPIX1"]) ** 2 + (
                y + 1 - h[2].header["CRPIX2"]
            ) ** 2
            t = a["TIME"]
            f = a["FLUX"][:, mask].astype(float)
            keep = (a["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(f).all(axis=1)
            for p, e, d in [
                (10.04556377, 129.09371, 3.2027),
            ]:
                if p == skip:
                    continue
                keep &= abs((t - e + p / 2) % p - p / 2) > d / 24
            if not keep.any():
                continue
            yield t[keep], f[keep], np.argsort(np.argsort(r2)) < min(3, len(r2) - 1)


def test(data, offset=0, d=D, P=P, E=E, deg=1, wing=0.55):
    out = []
    for t, f, core in data:
        for n in range(
            int(np.ceil((t.min() - E - offset) / P)),
            int(np.floor((t.max() - E - offset) / P)) + 1,
        ):
            x = t - (E + offset + n * P)
            mid = abs(x) < d / 2
            side = (abs(x) > 0.15) & (abs(x) < wing)
            if (
                mid.sum() < max(1, d * 30)
                or min((side & (x < 0)).sum(), (side & (x > 0)).sum()) < 9
            ):
                continue
            model = np.vander(x, deg + 1, increasing=True)
            beta = np.linalg.lstsq(model[side], f[side], rcond=None)[0]
            diff = (model[mid] @ beta - f[mid]).mean(axis=0)
            out.append(
                [
                    n,
                    mid.sum(),
                    1e6 * diff.sum() / beta[0].sum(),
                    1e6 * diff[core].sum() / beta[0, core].sum(),
                    1e6 * diff[~core].sum() / beta[0, ~core].sum(),
                ]
            )
    return np.array(out)


def report(a):
    print(
        len(a),
        int((a[:, 2] > 0).sum()),
        np.round(a[:, 2:].mean(0), 2),
        np.round(a[:, 2:].std(0, ddof=1) / np.sqrt(len(a)), 2),
    )


if __name__ == "__main__":
    data = list(read())
    print(len(data), "quarters")
    a = test(data)
    print(a.round(1))
    np.savetxt(
        "events108.csv",
        a,
        fmt="%.5f",
        delimiter=",",
        header="cycle,cadences,total_ppm,inner_ppm,outer_ppm",
    )
    clean = a[~np.isin(a[:, 0], [0, 4])]
    for label, sub in [
        ("all", a),
        ("exclude near b", clean),
        ("even", clean[clean[:, 0] % 2 == 0]),
        ("odd", clean[clean[:, 0] % 2 == 1]),
        ("early", clean[clean[:, 0] < 0]),
        ("late", clean[clean[:, 0] > 0]),
        ("opposite", test(data, P / 2)),
        (
            "known b",
            test(list(read(10.04556377)), 0, 3.2027 / 24, 10.04556377, 129.09371),
        ),
    ]:
        print(label, end=" ")
        if len(sub) > 1:
            report(sub)
        else:
            print("insufficient")
    print(
        "mean range dropping one",
        np.round(
            [
                f((clean[:, 2].sum() - clean[:, 2]) / (len(clean) - 1))
                for f in (min, max)
            ],
            1,
        ),
    )
    controls = [test(data, o) for o in np.linspace(0.75, P - 0.75, 1000)]
    controls = [z[:, 2] for z in controls if len(z) >= len(clean)]
    for fn in [np.mean, np.median]:
        ref = np.array([fn(x) for x in controls])
        print(
            fn.__name__,
            fn(clean[:, 2]),
            len(ref),
            sum(ref >= fn(clean[:, 2])),
            sum(ref <= -fn(clean[:, 2])),
        )
