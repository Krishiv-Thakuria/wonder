"""Check leverage of high-residual dates and full-year omissions, refitting the nuisance terms."""

from parkvisits import base, np, prediction, project, read, write
from pulsemodel import model


def measure(rows, info):
    (t, w, q, y, _), _ = model(rows, info)
    ref = prediction()
    g = project(w * np.array([float(v["forecast"]) for v in rows]), q)
    norm = g @ g
    coef = y @ g / norm
    fac = 1000 * np.hypot(float(ref["cos"]), float(ref["sin"]))
    j = np.unique(np.floor(t / 120), return_inverse=True)[1]
    scatter = np.linalg.norm(np.bincount(j, weights=g * (y - coef * g))) / norm * fac
    return coef * fac, scatter


def run():
    fields = read("parkvisits.csv")
    info = next(v for v in read(base / "pulseinfo.csv") if v["name"] == "J1909-3744")
    out = []
    for tag in ["receiver", "daily"]:
        if tag == "receiver":
            rows = fields
        else:
            rows = [
                dict(**r, whitened=r["delay"], mhz=1300.0)
                for r in read("parkdaily.csv")
            ]
        years = np.floor(np.array([float(v["t"]) for v in rows]) / 365.25).astype(int)
        a, b = measure(rows, info)
        values = []
        for yr in sorted(set(years)):
            x, y = measure([r for r, k in zip(rows, years) if k != yr], info)
            values.append(x)
            out.append(dict(kind=tag, drop=yr, amp_ns=x, se120=y))
        out.append(dict(kind=tag, drop="none", amp_ns=a, se120=b))
        print(tag, len(rows), np.round([a, b, min(values), max(values)], 2))
    write("parkstress.csv", out)


if __name__ == "__main__":
    run()
