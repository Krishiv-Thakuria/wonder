"""Exclude reflected-filter edges and search again for transits."""

from blind108 import light, scan, P, np, write

if __name__ == "__main__":
    for width in [39, 57, 81]:
        t, y, s = light(width)
        # Remove points for which the running median touches a masked or missing interval.
        times = np.r_[t[0], t[:-1][np.diff(t) > 0.08], t[1:][np.diff(t) > 0.08], t[-1]]
        times.sort()
        i = np.searchsorted(times, t)
        ok = (
            np.minimum(abs(t - times[i]), abs(t - times[np.maximum(0, i - 1)]))
            > 0.5 * width * 0.02044
        )
        print(width, len(t), ok.sum(), flush=True)
        out = []
        for sign in (1, -1):
            a = scan(t[ok], y[ok], s[ok], sign)
            for j, r in enumerate(a):
                if j < 3 or abs(r["period"] - P) < 0.025:
                    print(
                        sign,
                        j + 1,
                        round(r["period"], 6),
                        round(r["score"], 2),
                        r["n"],
                        r["pos"],
                        round(r["drift"], 4),
                        flush=True,
                    )
            out += a
        write(f"edges108_{width}.csv", out)
