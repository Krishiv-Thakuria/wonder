"""Estimate sensitivity given the actual dates of a set of circular transit predictions."""

from cygvet import clocks, direct, np, profiles, tick, write


def run():
    x = clocks()
    rows = []
    base = profiles()[0]
    for depth in [0, 40, 80, 160, 320]:
        for i in range(2, len(x), 64):
            p, e = x[i] * tick
            t = profiles(add=(p, e, 0.16, depth))[0] if depth else base
            scores, y, n, b, _ = direct(t, x[i : i + 1], np.zeros(len(t)))
            s = scores[0, 2, 0]
            rows.append(
                dict(
                    id=i,
                    ppm=depth,
                    kepler_n=n[0, 0, 2],
                    tess_n=n[0, 1, 2],
                    kepler=min(y[0, 0, 2, :2]),
                    tess=min(y[0, 1, 2, :2]),
                    line=y[0, :, 2, 2:].min(),
                    score=s,
                    above=int(s >= 3.5),
                )
            )
        a = [z for z in rows if z["ppm"] == depth]
        print(depth, len(a), sum(z["above"] for z in a), flush=True)
        write("cyginject.csv", rows)


if __name__ == "__main__":
    run()
