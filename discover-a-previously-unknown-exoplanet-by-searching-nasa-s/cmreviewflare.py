"""Audit the Seli et al. flare times and mask the catalogued S26 peak."""

from cmnoise import (
    np,
    readobs,
    e,
    p,
    curves,
    kernel,
    valid,
    blocks,
    timing,
    matched,
    write,
    source,
)

from cmreviewcatalog import match


def run():
    peak = match()
    t, y = readobs(26)
    y = y[:, 1]
    mid = e + p * round((np.median(t) - e) / p)
    w, white, _ = kernel(26, t, y, mid)
    x = (t - mid) * 1440
    out = []
    models = list(curves(26, mid))
    for cut in [0, 5, 10, 20, 40]:
        for j, (lo, hi) in enumerate(blocks(26)):
            ok = (
                (x >= lo * 60)
                & (x <= hi * 60)
                & valid(t)
                & (abs(t - peak) * 1440 > cut)
            )
            u = x[ok]
            m = np.column_stack([np.interp(u, timing, h) for name, h in models])
            for method, k, I, U, bad in matched(u, y[ok], m, w, white):
                if method != "correlated":
                    continue
                out.append(
                    dict(
                        cut=cut,
                        part=j,
                        name=models[k][0],
                        points=len(u),
                        deep=sum(m[:, k] > 800),
                        info=I,
                        product=U,
                        gain=2 * U - I,
                        scale=U / I,
                    )
                )
        a = [r for r in out if r["cut"] == cut and r["part"] == 1]
        print(cut, a[0]["points"], [(round(r["gain"], 2), int(r["deep"])) for r in a])
    write("cmreviewmask.csv", out)


if __name__ == "__main__":
    run()
