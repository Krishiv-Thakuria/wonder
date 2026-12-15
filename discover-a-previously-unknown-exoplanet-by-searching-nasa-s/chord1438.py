"""Can a slow change in the transit duration of TOI-1438 b or c be seen?"""

import gzip
import sys
from hashlib import sha256
from pathlib import Path

from scipy.optimize import least_squares

from pull1438 import e, np, p, write
from sensitivity1438 import names, photometry, sample


def save():
    blocks = list(photometry())
    files = []
    for name in sorted(names()):
        f = Path(name.replace("_tp.fits", "_lc.fits"))
        files.append(dict(name=f.name, sha256=sha256(f.read_bytes()).hexdigest()))
    write("chordfiles.csv", files)
    allrows = []
    for i in (1, 2):
        for n, s, x, y, w in sample(blocks, i):
            allrows.append(
                np.column_stack(
                    [x * 0 + i, x * 0 + n, x * 0 + s, x, y, x * 0 + w[0], x * 0 + w[1]]
                )
            )
    with gzip.open("chordphot.csv.gz", "wt") as out:
        np.savetxt(
            out,
            np.vstack(allrows),
            fmt="%d,%d,%d,%.10f,%.10f,%.10f,%.8f,%.8f",
            header="body,cycle,sector,dt_s,raw,corr,raw_sigma,corr_sigma",
            comments="",
        )


def calc(a, i, col, order, inject=0, fixed=False):
    # Offset times relative to a published clock. Only known b and c are used.
    _, cycle, sector, x, yr, yc, sr, sc = a[a[:, 0] == i].T
    groups, g = np.unique(cycle, return_inverse=True)
    sectors, h = np.unique(sector, return_inverse=True)
    y = (yr, yc)[col]
    sigma = (sr, sc)[col]
    year = (e[i] + p[i] * cycle - 2668.78) / 365.25
    design = np.stack([np.ones(len(x)), x / 9000, (x / 9000) ** 2], axis=1)[
        :, : order + 1
    ]

    def total(v, idx=g):
        return np.stack([np.bincount(idx, weights=b) for b in v.T], axis=-1)

    mat = total((design[:, :, None] * design[:, None, :]).reshape(len(x), -1)).reshape(
        len(groups), order + 1, order + 1
    )
    left = np.einsum("ij,ijk->ik", design, np.linalg.inv(mat)[g])

    def proj(v):
        y = v.reshape(len(x), -1)
        result = np.zeros_like(y)
        for j in range(order + 1):
            result += left[:, j, None] * total(design[:, j, None] * y)[g]
        return (y - result).reshape(v.shape)

    # Common total duration, ingress, center, depth, and linear evolution.
    def shape(q):
        amp, duration, edge, tc, period, adot, tdot, idot = q
        u = x[:, None] - tc - period * year[:, None] + np.arange(-50, 51, 20)[None, :]
        d = duration + tdot * year
        j = edge + idot * year
        m = amp + adot * year
        ratio = (d[:, None] * 0.5 - abs(u)) / j[:, None]
        contact = ((ratio > 0) & (ratio < 1)).astype(float)
        f = np.clip(ratio, 0, 1).mean(axis=1)
        model = -m * f
        da = -f
        dd = -0.5 * m / j * contact.mean(1)
        de = m / j * (ratio * contact).mean(1)
        dc = -m / j * (np.sign(u) * contact).mean(1)
        jac = np.column_stack(
            [da, dd, de, dc, dc * year, da * year, dd * year, de * year]
        )
        return model, jac

    u0 = np.array([800.0, (3750 if i == 1 else 6020), 980.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    if inject:
        y = y + shape(u0 + [0, 0, 0, 0, 0, 0, inject, 0])[0] - shape(u0)[0]

    def loss(v):
        return proj(shape(v)[0] - y) / sigma

    def jac(v):
        return proj(shape(v)[1]) / sigma[:, None]

    # Parameterize both ends of the time span by a half-depth width
    # and an ingress length. Keep ingress positive even for strong drift.
    t0, t1 = min(year), max(year)
    T = np.eye(8)
    for j, yearval in enumerate([t0, t1]):
        T[1 + j] = [0, 1, -1, 0, 0, 0, yearval, -yearval]
        T[6 + j] = [0, 0, 1, 0, 0, 0, 0, yearval]
    C = np.linalg.inv(T)
    if fixed:
        C[:, 6] += C[:, 7]
        C = C[:, :7]
    bounds = (
        [300, 1900, 1900, -440, -150, -100, 150, 150][: C.shape[1]],
        [1800, 6800, 6800, 440, 150, 100, 1850, 1850][: C.shape[1]],
    )
    trials = []
    for edge in [440, 970, 1480]:
        guess = (T @ u0)[: C.shape[1]]
        guess[6:] = edge
        trials.append(
            least_squares(
                lambda z: loss(C @ z),
                guess,
                jac=lambda z: jac(C @ z) @ C,
                x_scale="jac",
                bounds=bounds,
                ftol=1e-9,
                max_nfev=90,
            )
        )
    res = min(trials, key=lambda r: r.cost)
    assert res.success
    m, j = C @ res.x, res.jac
    inv = np.linalg.inv(j.T @ j)
    score = total(res.fun[:, None] * j, h)
    correction = len(sectors) / (len(sectors) - 1)
    cov = C @ inv @ score.T @ score @ inv @ C.T * correction
    err = np.sqrt(np.maximum(0, np.diag(cov)))
    # First-order deletion diagnostic only. Near a constraint the unconstrained
    # tangent approximation need not represent an actual deletion.
    loo = (
        np.array(
            [
                C @ np.linalg.solve(j[h != r].T @ j[h != r], s)
                for r, s in enumerate(score)
            ]
        )
        + m
    )
    q = np.array([0, 0, 0, 0, 0, 0, 1, -1])
    slope = q @ m
    se = np.sqrt(q @ cov @ q)
    print(
        i,
        col,
        order,
        inject,
        fixed,
        [round(z, 1) for z in [m[6], err[6], slope, se, *res.x[6:]]],
        flush=True,
    )
    row = dict(
        body="bc"[i - 1],
        col=col,
        order=order,
        inject=inject,
        fixed_edge=int(fixed),
        chi2=res.cost * 2,
        on_bound=int(np.any(res.active_mask)),
        half=m[1] - m[2],
        half_slope=slope,
        half_slope_err=se,
        half_loo_min=min(loo @ q),
        half_loo_max=max(loo @ q),
        windows=len(groups),
        sectors=len(sectors),
        start=min(year),
        end=max(year),
        loo_min=min(loo[:, 6]),
        loo_max=max(loo[:, 6]),
    )
    for key, v, r in zip(
        [
            "ppm",
            "duration",
            "ingress",
            "mid",
            "mid_slope",
            "ppm_slope",
            "duration_slope",
            "ingress_slope",
        ],
        m,
        err,
    ):
        row[key] = v
        row[key + "_err"] = r
    return row


def run():
    a = np.loadtxt("chordphot.csv.gz", skiprows=1, delimiter=",")
    out = []
    for i in (1, 2):
        for col in (1, 0):
            for order in (1, 2):
                for inject, fixed in [(0, False), (0, True), (90, True)]:
                    out.append(calc(a, i, col, order, inject, fixed))
                    write("chord1438.csv", out)


if __name__ == "__main__":
    if "--save" in sys.argv:
        save()
    run()
