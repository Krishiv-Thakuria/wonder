"""Use only out-of-event samples to predict apparent transits of small hot stars."""

from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

from compact109 import collect
from lateprofile import Path, fits, np, prepare, read, sector, standardize, write

base = Path(__file__).resolve().parent
tic = "161402643"


def harmonic(t, y, mask, maxn=12, threshold=27):
    # FITS exposures have irregular gaps. Treat a mode as coherent only within
    # a sector, then fit different coefficients to SAP and PDCSAP.
    u = t - np.mean(t[mask])
    x = u[mask]
    yy = y[mask]
    z = yy[:, 0]

    def design(u, params):
        return np.column_stack(
            [
                np.ones(len(u)),
                u / 13,
                *[trig(2 * np.pi * u * f) for f in params for trig in [np.cos, np.sin]],
            ]
        )

    modes = []
    power = []
    for j in range(maxn):
        A = design(x, modes)
        res = z - A @ np.linalg.lstsq(A, z, rcond=None)[0]
        obj = LombScargle(x, res)
        freq, powr = obj.autopower(
            minimum_frequency=3.0,
            maximum_frequency=135.0,
            samples_per_peak=6,
            method="fast",
        )
        best = freq[powr.argmax()]
        # Compute the single-sinusoid fit using actual rather than gridded times.
        sol = minimize_scalar(
            lambda f: -obj.power(f, method="cython"),
            bounds=(best - 0.012, best + 0.012),
            method="bounded",
        )
        gain = -sol.fun * len(x) / 2
        if gain < threshold or any(abs(sol.x - f) < 0.5 / np.ptp(x) for f in modes):
            break
        modes.append(sol.x)
        power.append(gain)
    A = design(u, modes)
    coef = np.linalg.lstsq(A[mask], yy, rcond=None)[0]
    model = A[:, 2:] @ coef[2:]
    amp = np.hypot(coef[2::2, 0], coef[3::2, 0])
    return model, list(zip(modes, amp, power))


def evaluate(v, r, pooled=None):
    assert v["tic"] == r["tic"]
    p, e, d = [float(r[k]) for k in ["new_p", "new_e", "d"]]
    h = int(r["sign"])
    full = []
    logs = []
    checks = []
    for name in v["search"].split():
        t, y = prepare(name)
        off = abs((t - e + p / 2) % p - p / 2) / d
        keep = off > 1.1
        est, modes = (
            harmonic(t, y, keep) if pooled is None else pooled(name, t, y, keep)
        )
        synthetic = -1000.0 * np.clip((0.5 - off) / 0.18, 0.0, 1.0)[:, None]
        assert np.all(synthetic[keep] == 0)
        grid = np.arange(int(np.ceil(t[0] * 720)), int(t[-1] * 720) + 1) / 720
        n = np.arange(
            int(np.floor((t[0] - e) / p)) - 1, int(np.ceil((t[-1] - e) / p)) + 1
        )
        ix = np.rint((n * p + e - grid[0]) * 720).astype(int)
        ix = ix[(ix >= 0) & (ix < len(grid))]
        # Use exactly the same grid and precomputed local support for all three series.
        groups = []
        for flux in [y, y - est, y - est + synthetic]:
            a = fits(t, flux, grid, [d])
            ii = ix[a[0, ix, 4] > 0]
            groups.append(np.column_stack([a[0, ii, :2], standardize(a)[0, ii, :]]))
        raw, res, inj = groups
        full.append(np.column_stack([raw, res, inj]))
        for k, (f, amp, powr) in enumerate(modes):
            logs.append(
                dict(
                    rank=int(r["rank"]),
                    sign=h,
                    sector=sector(name),
                    order=k + 1,
                    f=f,
                    ntrain=sum(keep),
                    amplitude=amp,
                    power=powr,
                    multiple=p * f,
                )
            )
        checks.append(
            dict(
                rank=int(r["rank"]),
                sign=h,
                sector=sector(name),
                n=len(raw),
                nmodes=len(modes),
                observed=raw[:, 0].mean(),
                predicted=(raw - res)[:, 0].mean(),
                remaining=res[:, 0].mean(),
                injected=(inj - res)[:, 0].mean(),
            )
        )
    a = np.vstack(full)
    N = len(a)

    def evaluate_offset(z):
        b = h * z[:, 2:].sum(axis=0) / np.sqrt(N)
        return b @ np.array([0.375, 0.375, 0.125, 0.125])

    obs, rem, add = np.split(a, 3, axis=1)
    row = dict(
        tic=v["tic"],
        rank=r["rank"],
        sign=h,
        p=p,
        e=e,
        d=d,
        n=N,
        before=evaluate_offset(obs),
        after=evaluate_offset(rem),
        corrected=obs[:, 0].mean(),
        model=(obs - rem)[:, 0].mean(),
        residual=rem[:, 0].mean(),
        err=np.std(rem[:, 0], ddof=1) / np.sqrt(N),
        raw=obs[:, 1].mean(),
        raw_res=rem[:, 1].mean(),
        inject=np.mean(add[:, 0] - rem[:, 0]),
    )
    assert abs(row["before"] - float(r["value"])) < 1e-4
    print(
        h,
        row["rank"],
        N,
        *(
            round(float(row[z]), 2)
            for z in [
                "before",
                "after",
                "corrected",
                "model",
                "residual",
                "err",
                "inject",
            ]
        ),
        flush=True,
    )
    return row, logs, checks


if __name__ == "__main__":
    import sys

    target = sys.argv[1] if len(sys.argv) > 1 else tic
    assert target.isdigit()
    Path("compact109").mkdir(exist_ok=True)
    suffix = "" if target == tic else "_" + target
    v = next(r for r in read(base / "latestars.csv") if r["tic"] == target)
    for f in v["search"].split():
        collect(f)
    here = Path(f"latework/{target}.csv")
    rows = read(here if here.exists() else base / f"lateosc_input{suffix}.csv")
    out = []
    modes = []
    stats = []
    for r in rows:
        if int(r["rank"]) > 3:
            continue
        x, y, z = evaluate(v, r)
        out.append(x)
        modes.extend(y)
        stats.extend(z)
        write(f"lateosc{suffix}.csv", out)
        write(f"lateosc_modes{suffix}.csv", modes)
        write(f"lateosc_sectors{suffix}.csv", stats)
