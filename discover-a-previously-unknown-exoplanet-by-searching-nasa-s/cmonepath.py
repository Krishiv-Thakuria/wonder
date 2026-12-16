"""Estimate how quickly the source of the deficits moves on the sky."""

from pathlib import Path
from compact109 import np, read, write, base
import sys

names = ["plane_sap6", "tilt_sap6", "original"]


def source(f):
    return read(Path(f) if Path(f).exists() else base / f)


def arrays(prefix="cmfollow"):
    meta = {
        int(r["sector"]): {
            k: float(v) for k, v in r.items() if k not in ("file", "sha")
        }
        for r in source(prefix + "files.csv")
    }
    d = [
        {k: float(v) if k != "fit" else v for k, v in r.items()}
        for r in source(prefix + ".csv")
    ]
    return meta, d


def collect(meta, rows, name):
    cols = []
    controls = []
    for s, r in meta.items():
        q = [u for u in rows if u["fit"] == name and u["sector"] == s]
        target = [u for u in q if not u["shift"]]
        other = [u for u in q if u["shift"]]
        if not target or len(other) < 6:
            continue
        a = target[0]
        J = np.array([[r["xx"], r["xy"]], [r["yx"], r["yy"]]])
        A = np.linalg.inv(J)
        motion = np.array([r["u"], r["v"]])
        rate = np.linalg.norm(motion)
        basis = np.array([motion, [-motion[1], motion[0]]]) / rate
        m = basis @ np.array([a["east"], a["north"]])

        # Empirical shifts have different support. Rescale by their relative
        # propagated pixel noise. Retain the two components together.
        def scale(v):
            return np.linalg.norm([v["ne"], v["nn"]]) / np.sqrt(2.0)

        draw = np.array([[v["east"], v["north"], v["amp"]] for v in other])
        draw[:, :2] = draw[:, :2] @ basis.T
        draw *= np.array([scale(a) / scale(v) for v in other])[:, None]
        est = np.linalg.norm((basis @ A) @ np.diag([a["ne"], a["nn"]]), axis=1)
        err = np.maximum(est, np.std(draw[:, :2], axis=0, ddof=1))
        cols.append(
            dict(
                fit=name,
                sector=s,
                year=r["year"],
                rate=rate,
                amp=a["amp"],
                along=m[0],
                across=m[1],
                sig_along=err[0],
                sig_across=err[1],
                controls=len(other),
                sigma=a["noise"],
            )
        )
        controls.append(draw)
    return cols, controls


def line(t, y, a, sigma):
    X = np.column_stack([a, a * (t - 2023.0)])
    W = np.linalg.pinv(X / sigma[:, None]) / sigma
    beta = W @ y
    return beta, np.sqrt(np.sum((W * sigma) ** 2, axis=1)), W


def evaluate(cols, ctrl, rng):
    get = lambda k: np.array([r[k] for r in cols])
    t = get("year")
    rate = cols[0]["rate"]
    name = cols[0]["fit"]
    m = get("amp")
    out = []
    nmc = 32768
    sims = np.array([d[rng.integers(0, len(d), size=nmc)] - d.mean(0) for d in ctrl])
    for mode in ["observed", "equal"]:
        a = m if mode == "observed" else np.full(len(cols), 1000.0)
        for i, label in enumerate(["along", "across"]):
            target = rate if i == 0 else 0.0
            y = get(label)
            err = get("sig_" + label)
            (b, s), (db, ds), W = line(t, y, a, err)
            omit = [
                line(t[j], y[j], a[j], err[j])[0][1]
                for j in (np.arange(len(t)) != k for k in range(len(t)))
            ]
            # Sensitivity of the first moment to additive perturbations from the
            # same binary phases. We hold the noisy light-loss weights fixed.
            dist = W[1] @ sims[:, :, i]
            lo, hi = np.quantile(dist, [0.16, 0.84])
            out.append(
                dict(
                    fit=name,
                    weight=mode,
                    direction=label,
                    n=len(t),
                    offset=b,
                    offset_err=db,
                    expected=target,
                    slope=s + target,
                    error=ds,
                    lo=s + target - hi,
                    hi=s + target - lo,
                    omit_low=min(omit) + target,
                    omit_high=max(omit) + target,
                )
            )
            if mode == "observed":
                print(
                    name,
                    label,
                    len(t),
                    np.round(
                        [
                            s + target,
                            ds,
                            s + target - hi,
                            s + target - lo,
                            min(omit) + target,
                            max(omit) + target,
                        ],
                        3,
                    ),
                )
    return out


def main(prefix="cmfollow"):
    rng = np.random.default_rng(94582)
    meta, data = arrays(prefix)
    out = []
    detail = []
    for name in names:
        cols, ctrl = collect(meta, data, name)
        detail += cols
        out += evaluate(cols, ctrl, rng)
    if prefix == "cmfollow":
        write("cmonepath.csv", out)
        write("cmonepath_visits.csv", detail)


if __name__ == "__main__":
    main(*sys.argv[1:])
