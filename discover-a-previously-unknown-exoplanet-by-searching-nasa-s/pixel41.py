"""Independent pixel test of the frozen R6 discovery prediction."""

from astropy.io import fits
import numpy as np, glob

P, E, D = 41.012986, 876.06727, 4.72 / 24


def read(skip=0):
    for name in sorted(glob.glob("kplr009718066-*_lpd-targ.fits.gz")):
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
                (16.09227518, 142.51659, 2.1072),
                (28.9060526, 158.82431, 3.099),
            ]:
                if p == skip:
                    continue
                keep &= abs((t - e + p / 2) % p - p / 2) > d / 24
            yield t[keep], f[keep], r2 < 1.35**2


def test(data, offset=0, d=D, P=P, E=E):
    out = []
    for t, f, core in data:
        for n in range(
            int(np.ceil((t.min() - E - offset) / P)),
            int(np.floor((t.max() - E - offset) / P)) + 1,
        ):
            x = t - (E + offset + n * P)
            mid = abs(x) < d / 2
            side = (abs(x) > 0.15) & (abs(x) < 0.55)
            if (
                mid.sum() < max(1, d * 30)
                or min((side & (x < 0)).sum(), (side & (x > 0)).sum()) < 9
            ):
                continue
            model = np.column_stack([np.ones(len(x)), x])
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
    a = test(data)
    np.savetxt(
        "events41.csv",
        a,
        fmt="%.5f",
        delimiter=",",
        header="cycle,cadences,total_ppm,inner_ppm,outer_ppm",
    )
    for sub in (
        a,
        a[a[:, 0] % 2 == 0],
        a[a[:, 0] % 2 == 1],
        test(data, P / 2),
        test(data, 0, 0.564 / 24),
    ):
        report(sub)

    controls = [test(data, o)[:, 2] for o in np.linspace(0.75, P - 0.75, 196)]
    for fn in (np.mean, np.median, lambda v: np.mean(v > 0)):
        scores = np.array([fn(v) for v in controls])
        print(
            "trial, control max, controls >= trial",
            fn(a[:, 2]),
            max(scores),
            sum(scores >= fn(a[:, 2])),
        )
    for p, e, d in [(16.09227518, 142.51659, 2.1072), (28.9060526, 158.82431, 3.099)]:
        print(p)
        report(test(list(read(p)), 0, d / 24, p, e))
