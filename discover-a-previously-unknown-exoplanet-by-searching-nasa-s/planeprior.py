"""Check how well orbital periods and other transit lengths constrain crossing time."""

from planesample import fields, read, write
import numpy as np
import sys


def subset():
    stars = {v["tic"] for v in fields()}
    data = []
    for v in read("toi.csv"):
        if v["TIC ID"] not in stars or v["TFOPWG Disposition"] not in (
            "KP",
            "CP",
            "PC",
        ):
            continue
        p, t, r = [
            float(v[f] or 0)
            for f in ["Period (days)", "Duration (hours)", "Planet Radius (R_Earth)"]
        ]
        if not (0 < r < 4 and t > 0 and p > 0):
            continue
        data.append(
            dict(
                tic=v["TIC ID"],
                toi=v["TOI"],
                status=v["TFOPWG Disposition"],
                period=p,
                epoch=float(v["Epoch (BJD)"]) - 2457000,
                hours=t,
                r=r,
            )
        )
    write("planeknown.csv", data)


def radius(v, p):
    return (float(v["mass"]) * (np.asarray(p) / 365.25) ** 2) ** (1 / 3) / (
        0.00465047 * float(v["radius"])
    )


def duration(a, p, q, r):
    # Circular orbit. q=abs(cos inclination), r=planet-to-star radius ratio.
    s = ((1 + r) ** 2 - (a * q) ** 2) / (a**2 * (1 - q * q))
    return 24 * p / np.pi * np.arcsin(np.sqrt(np.clip(s, 0, 1)))


def infer(v, known):
    cosines = []
    lengths = []
    for u in known:
        p, h, rp = [float(u[k]) for k in ("period", "hours", "r")]
        r = rp * 0.009158 / float(v["radius"])
        a = radius(v, p)
        s = np.sin(np.pi * h / (24 * p)) ** 2
        q = np.sqrt(max(0, ((1 + r) ** 2 / a**2 - s) / (1 - s)))
        cosines.append(q)
        lengths.append(h / p ** (1 / 3) / (1 + r))
    return np.median(cosines), np.median(lengths)


def predict(v, known, p, r):
    q, L = infer(v, known)
    a = radius(v, p)
    central = duration(a, p, 0, r)
    return central, duration(a, p, q, r), L * p ** (1 / 3) * (1 + r)


def run():
    data = read("planeknown.csv")
    z = []
    for v in fields():
        rows = [r for r in data if r["tic"] == v["tic"]]
        assert len(rows) == int(v["small"])
        for j, x in enumerate(rows):
            p, h, rp = [float(x[k]) for k in ("period", "hours", "r")]
            r = rp * 0.009158 / float(v["radius"])
            c, shared, scaled = predict(v, rows[:j] + rows[j + 1 :], p, r)
            z.append(dict(**x, central=c, common=shared, scaled=scaled))
    write("planecheck.csv", z)
    for k in ("central", "common", "scaled"):
        ratio = np.array([v[k] / float(v["hours"]) for v in z])
        print(
            k,
            len(z),
            "no crossing",
            sum(ratio == 0),
            "median |fractional error|",
            round(np.median(abs(1 - ratio)), 3),
            "within 25%",
            sum(abs(ratio - 1) <= 0.25),
        )
    for keys in [
        ("central", "scaled"),
        ("central", "common"),
        ("central", "scaled", "common"),
    ]:
        arr = np.array(
            [min(abs(1 - v[k] / float(v["hours"])) for k in keys) for v in z]
        )
        print(keys, round(np.median(arr), 3), sum(arr <= 0.25))


if __name__ == "__main__":
    if "--select" in sys.argv:
        subset()
    run()
