"""Conditional epochs of the two very different alternating eclipse fits."""

from beatlist import read, write
from calendar6257 import utc
from pair6257 import np, ratio
from pairbins import e, p
from pairscore import choose


def timing(r, n):
    return e + p * n + (float(r["t0"]) + float(r["drift"]) * (n - 80) / 80) / 24


def events(r, cycle):
    second = (cycle + int(r["parity"])) % 2
    return np.where(second, float(r["h2"]), float(r["h1"])), np.where(
        second, float(r["d2"]), float(r["d1"])
    ) * (1 + ratio) / (ratio * 10000)


def build():
    dates = read("calendar6257.csv")
    n = np.array([int(v["cycle"]) for v in dates])
    out = []
    old = read("ps1checks.csv")
    matched = read("matched6257.csv")
    for c in (0, 1):
        r = choose(c, "all")
        t = timing(r, n)
        h, loss = events(r, n)
        start, mid, end = [utc(v) for v in (t - h / 48, t, t + h / 48)]
        for i, d in enumerate(dates):
            out.append(
                dict(
                    col=c,
                    cycle=n[i],
                    planet_utc=d["center_utc"],
                    binary_utc=mid[i][:16],
                    first_utc=start[i][:16],
                    last_utc=end[i][:16],
                    hours=h[i],
                    peak_percent=loss[i],
                    planet_clear=d["clear_8h"],
                )
            )
        for k, a in [
            ("PS1", np.array([float(d["btjd"]) for d in old if d["toi"] == "6257"])),
            (
                "PS1 companion",
                np.array(
                    [
                        float(d["btjd"])
                        for d in old
                        if d["toi"] == "6257" and d["order"] == "1"
                    ]
                ),
            ),
            (
                "ZTF",
                np.array([float(d["bjd"]) for d in matched if d["role"] == "test"]),
            ),
        ]:
            j = np.rint((a - e) / p).astype(int)
            dt = np.abs(a - timing(r, j)) * 24
            span, _ = events(r, j)
            print(c, k, len(a), sum(dt < span / 2), round(min(dt - span / 2), 2))
    write("paircalendar.csv", out)


if __name__ == "__main__":
    build()
