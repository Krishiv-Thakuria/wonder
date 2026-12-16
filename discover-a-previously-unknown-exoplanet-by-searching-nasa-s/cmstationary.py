"""Perturb both deficit and image position using the other binary phases in time."""

from cmonepath import collect, arrays, names, np, write
import sys


def fit(A, Y, t, w):
    # Flux A and first moment Y have rows for visits and columns for trials.
    # Fit a position at 2023 and a velocity via the 2x2 weighted normal matrix.
    B = A * t
    aa = (A * A * w).sum(0)
    ab = (A * B * w).sum(0)
    bb = (B * B * w).sum(0)
    ay = (A * Y * w).sum(0)
    by = (B * Y * w).sum(0)
    det = aa * bb - ab * ab
    return (ay * bb - ab * by) / det, (aa * by - ab * ay) / det


def run(prefix="cmfollow"):
    rng = np.random.default_rng(159287)
    meta, rows = arrays(prefix)
    out = []
    for name in names:
        cols, ctrl = collect(meta, rows, name)
        get = lambda k: np.array([r[k] for r in cols])[:, None]
        t = get("year") - 2023.0
        rate = cols[0]["rate"]
        w = get("sig_along") ** -2
        A = get("amp")
        Y = get("along")
        b, s = fit(A, Y, t, w)
        true = (s + rate)[0]
        sims = np.array(
            [d[rng.integers(0, len(d), size=32768)] - d.mean(0) for d in ctrl]
        )
        for amp, depth in (("observed", A), ("common", np.full_like(A, 1000.0))):
            for target in (rate, 0.0):
                rel = target - rate
                # Free offset at the chosen velocity. The null is deliberately
                # allowed to be a stationary star anywhere near the binary.
                offset = float(
                    (w * depth * (Y - rel * t * depth)).sum() / (w * depth**2).sum()
                )
                M = depth * (offset + rel * t)
                _, v = fit(depth + sims[:, :, 2], M + sims[:, :, 0], t, w)
                V = v + rate
                lo, med, hi = np.quantile(V, [0.025, 0.5, 0.975])
                reach = np.count_nonzero(V >= true)
                print(
                    name,
                    amp,
                    round(target, 3),
                    np.round([true, offset, lo, med, hi], 2),
                    reach,
                )
                out.append(
                    dict(
                        fit=name,
                        depths=amp,
                        expected=target,
                        measured=true,
                        intercept=offset,
                        lo=lo,
                        median=med,
                        hi=hi,
                        ge=reach,
                        draws=len(V),
                    )
                )
    if prefix == "cmfollow":
        write("cmstationary.csv", out)


if __name__ == "__main__":
    run(*sys.argv[1:])
