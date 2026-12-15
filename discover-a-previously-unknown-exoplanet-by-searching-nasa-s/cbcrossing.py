"""Look through the data gaps in the two exceptional binary period selections."""

from scipy.optimize import brentq

from beatlist import write
from cbflux import fold, np, path, read
from cbinterleave import passes


def gather():
    stars = {r["kic"]: r for r in read("cbstars.csv")}
    candidates = passes()
    record = []
    images = []
    clips = {}
    for r in read("cbinterleave.csv"):
        if r["id"] not in ["5", "6"] or r["slot"] != "0":
            continue
        k = r["kic"]
        v = stars[k]
        z = candidates[int(r["id"])]
        assert k == z["kic"] and int(z["sign"]) == 1
        b, t0 = float(v["p"]), float(v["t0"])
        mid = float(r["time"])
        h = float(z["shift"])
        d = float(z["width"])
        x = mid + h * np.sin((mid - t0) * 2 * np.pi / b)

        def dtimes(x):
            return brentq(
                lambda t: t + h * np.sin((t - t0) * 2 * np.pi / b) - x,
                x - h - 0.001,
                x + h + 0.001,
            )

        left, right = [dtimes(x + dt) - mid for dt in [-0.5 * d, 0.5 * d]]
        q = int(r["q"])
        if (k, q) not in clips:
            with np.load(path(k, q)) as data:
                t = data["t"]
                y = data["y"].T.astype(float)
                y = 1.0e6 * (y / np.median(y, axis=0) - 1)
                clips[k, q] = (t, y)
        t, y = clips[k, q]
        in_range = abs(t - mid) < 1.25 * b
        u = t[in_range] - mid
        f = y[in_range]
        phase = fold(t[in_range], t0, b)
        sec = fold(phase, float(v["sep"]), 1)
        clean = (abs(phase) > 0.80 * float(v["pwidth"]) + 0.032 / b) & (
            abs(sec) > 0.80 * float(v["swidth"]) + 0.032 / b
        )
        before = clean & (u < left) & (u > left - 0.3)
        after = clean & (u > right) & (u < right + 0.3)
        inside = clean & (u >= left) & (u <= right)
        center = inside & (abs(u) < 0.03)
        properties = dict(
            kic=k,
            part=r["part"],
            cycle=r["cycle"],
            q=r["q"],
            mid=mid,
            hours=24 * (right - left),
            left=left * 24,
            right=right * 24,
            nearest_h=24 * min(abs(u[clean])),
            inside=sum(inside),
            center=sum(center),
            before=sum(before),
            after=sum(after),
        )
        record.append(properties)
        for a, w, ok in zip(u, f, clean):
            if abs(a) <= 1.05 or abs(abs(a) - b) < 1.05:
                images.append(
                    dict(
                        kic=k,
                        part=r["part"],
                        cycle=r["cycle"],
                        offset=a,
                        pdc=w[0],
                        sap=w[1],
                        clean=int(ok),
                    )
                )
    write("cbraw.csv", images)
    write("cbwindows.csv", record)


if __name__ == "__main__":
    gather()
