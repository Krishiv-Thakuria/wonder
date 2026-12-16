"""Does a timing offset inferred from one crossing improve the prediction of its partner?"""

from cmplayfit import (
    np,
    bank,
    source,
    write,
    data,
    statekeys,
    loss,
    dates,
    Path,
    sys,
    time,
)
from cmpace import grid, e, p
from cmshape import initial
from scipy.special import logsumexp

delays = np.arange(-120, 121, 2)
prior = -0.5 * (delays / 30.0) ** 2
prior -= logsumexp(prior)
zero = len(delays) // 2


def gains(rows, models):
    t, x, y, sig, s, j, g = rows.T
    v = y[None, :] + np.vstack([np.zeros(len(x)), models])
    w = np.ones_like(v)
    for _ in range(4):
        c = w.sum(1)
        d = w @ x
        h = w @ (x * x)
        z = (w * v).sum(1)
        b = (w * v) @ x
        det = c * h - d * d
        a = (h * z - d * b) / det
        slope = (c * b - d * z) / det
        r = (v - a[:, None] - slope[:, None] * x) / sig
        w = 1 / np.sqrt(1 + (r / 1.8) ** 2)
    costs = loss(r).sum(1)
    return costs[0] - costs[1:]


def check(r, q, state=None):
    s = int(r["sector"])
    assert len(q) == int(r["n"]) and (q[:, 4] == s).all()
    v = (
        state
        if state is not None
        else initial(1, np.array([float(r["dt"]), float(r["dp"]), 0.0, 0.0, 0.0, 0.0]))
    )
    row = dict(zip(statekeys, v), earth=float(r["earth"]))
    t = q[:, 0]
    center = e + p * round((np.median(t) - e) / p)
    sub = 7
    u = t[:, None] + np.arange(-3, 4) * 2 / sub / 1440
    models = np.vstack(list(grid(row, u, center, sub, delays, np.ones(len(delays)))))
    a, b = [gains(q[q[:, 5] == j], models[:, q[:, 5] == j]) for j in [0, 1]]
    fixed = a[zero] + b[zero]
    # Static separations and the integration grid are interpolated by cmpace.
    assert abs(fixed - float(r["gain"])) < 0.16, (s, fixed, r["gain"])
    ia, ib = np.argmax(a), np.argmax(b)

    def partner(x, y):
        # Average over all possible offsets using the first block only.
        return 2 * (logsumexp(prior + (x + y) / 2) - logsumexp(prior + x / 2))

    first = partner(b, a)
    second = partner(a, b)
    return dict(
        run=int(r["run"]),
        sector=s,
        shift=r["shift"],
        fixed=fixed,
        fixed_a=a[zero],
        fixed_b=b[zero],
        delay_a=delays[ia],
        delay_b=delays[ib],
        cross_a=a[ib],
        cross_b=b[ia],
        avg_a=first,
        avg_b=second,
        change=first + second - fixed,
        peak=a[ib] + b[ia] - fixed,
        shared_delay=delays[np.argmax(a + b)],
    )


def summary(rows):
    pool = []
    for run in sorted(set(int(v["run"]) for v in rows)):
        q = [v for v in rows if int(v["run"]) == run]
        assert len(q) == 15

        def subtotal(f, omit):
            return sum(float(v[f]) for v in q if int(v["sector"]) not in omit)

        pool.append(
            dict(
                run=run,
                total=subtotal("change", []),
                no26=subtotal("change", [26]),
                later=subtotal("change", [16, 26]),
                peak=subtotal("peak", []),
                positive=sum(float(r["change"]) > 0 for r in q),
                fixed=subtotal("fixed", []),
            )
        )
    for f in pool[0]:
        if f == "run":
            continue
        x = np.array([r[f] for r in pool])
        print(
            f,
            round(x[0], 2),
            round(np.median(x[1:]), 2),
            sum(x[1:] >= x[0]),
            flush=True,
        )
    write("cmshare.csv", pool)
    write("cmsharevisits.csv", rows)


def main(n=256):
    d = data("sap", 6)
    trials = source("cmplayparts.csv")
    donor = bank(d) if n else {}
    folder = Path("sharecache")
    folder.mkdir(exist_ok=True)
    out = []
    for i in range(n + 1):
        start = time.monotonic()
        f = folder / f"{i:04}.csv"
        if not f.exists():
            seq = []
            for r in trials:
                if int(r["run"]) != i:
                    continue
                s = int(r["sector"])
                if s in [24, 25]:
                    continue
                q = dict(donor[s])[int(r["shift"])] if i else d[d[:, 4] == s]
                seq.append(check(r, q))
            assert len(seq) == 15
            temp = f.with_suffix(".tmp")
            write(str(temp), seq)
            temp.replace(f)
            print(
                i,
                round(sum(r["change"] for r in seq), 2),
                round(time.monotonic() - start, 1),
                flush=True,
            )
        out.extend(source(str(f)))
    if n:
        summary(out)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 256)
