"""Score both regular and widened models on a common extended interval."""

from cmrace import np, p, e, proxy, trends, loss, objective, write
from cmwindow import series, pb, ep, mad, source
from cmlong import reference


def samples(key, w):
    all_data = []
    k = ["pdc", "sap"].index(key)
    for s in [76, 77, 78, 79, 80, 82, 83, 84, 85]:
        t, y, _ = series(s)
        loc = (t - e + p * 0.5) % p - p * 0.5
        phase = (t - ep) % (pb * 0.5)
        clean = abs(phase - pb * 0.25) < (pb * 0.25 - 0.048)
        noise = mad(np.diff(y[clean, k]), scale="normal") / np.sqrt(2)
        g = clean & (abs(loc) < 3.0)
        if g.sum() == 0:
            continue
        raw = y[g, k].copy()
        u = t[g]
        if w:
            raw -= reference(t, y, u, w)[:, k]
        idx = np.floor((u - ep) / (0.5 * pb)).astype(int)
        for a in np.unique(idx):
            q = idx == a
            if q.sum() < 60 or np.ptp(u[q]) < 0.14:
                continue
            x = u[q]
            z = raw[q] - np.median(raw[q])
            assert np.isfinite(z).all()
            all_data.extend(
                (b, 6 * (b - x.mean()), v, noise, s, 0, 10000 * s + a)
                for b, v in zip(x, z)
            )
    return np.array(all_data)


def run(key, w):
    a = samples(key, w)
    obj = trends(a)
    base = obj(np.zeros(len(a)))
    details = []
    for tag in ["cmrace", "cmwide"]:
        for row in source(f"{tag}_{key}{w}.csv"):
            model = row["model"]
            x = np.array(
                [float(row["x" + str(i)]) for i in range(8) if row["x" + str(i)]]
            )
            if model in ["forward", "reverse"]:
                if tag == "cmwide":
                    continue
                dim = objective(a, 1 if model == "forward" else -1, sub=7)[1](x)
            else:
                dim = proxy(a, x)
            gain = loss(base) - loss(obj(dim))
            name = ("wide_" if tag == "cmwide" else "") + model
            print(
                key, w, name, len(a), round(gain.sum(), 1), sum(dim > 500), flush=True
            )
            for sector in [76, 77, 78, 79, 80, 82, 83, 84, 85]:
                h = a[:, 4] == sector
                details.append(
                    dict(
                        key=key,
                        w=w,
                        model=name,
                        sector=sector,
                        n=sum(h),
                        inside=sum(dim[h] > 500),
                        gain=gain[h].sum(),
                    )
                )
    return details


if __name__ == "__main__":
    rows = []
    for key in ["sap", "pdc"]:
        for width in [6, 0]:
            rows.extend(run(key, width))
    write("cmracefull.csv", rows)
