"""Project the CARMENES search phases onto separate telescopes, without period tuning."""

from carm_dace import targets, nights, fetch, np
from carm_search import data, trig, fit, csv
from pathlib import Path


def models():
    stars = dict(data())
    chosen = set()
    for r in csv.DictReader(open("signals.csv")):
        k = r["star"]
        if (
            k not in targets
            or k in chosen
            or float(r["activity"]) > 0.21
            or float(r["gain"]) < 0.12
        ):
            continue
        chosen.add(k)
        a = stars[k]
        t, y, s = a[:, :3].T
        dt = t - t[0]
        X = np.column_stack(
            [np.ones(len(t)), dt / 365]
            + [trig(dt, 1 / float(p)) for p in r["prior"].split("|") if p]
        )
        p = float(r["period"])
        X = np.column_stack([X, trig(dt, 1 / p)])
        n = int(r["train"])
        S = np.hypot(s, np.median(s[:n]))
        coef = fit(X[:n], y[:n], S[:n])[-2:]
        yield k, p, t[0] - 2400000, coef


def check(k, p, start, coef):
    if not Path(targets[k] + ".json").exists():
        return
    d = fetch(targets[k])
    for name in sorted(set(d["instrument_name"])):
        if "CARMENES" in name:
            continue
        a = nights(d, name)
        if len(a) < 10:
            continue
        t, y, s = a.T
        signal = trig(t - start, 1 / p) @ coef
        X = np.column_stack((t - t.mean(), np.ones(len(y))))
        err = np.hypot(s, 2)
        z = y - X @ fit(X, y, err)
        h = signal - X @ fit(X, signal, err)
        yield dict(
            star=k,
            period=p,
            instrument=name,
            nights=len(t),
            corr=np.corrcoef(z, h)[0, 1],
            gain=1 - np.sum((z - h) ** 2) / np.sum(z**2),
            scale=z @ h / (h @ h),
        )


if __name__ == "__main__":
    rows = [r for m in models() for r in check(*m)]
    with open("independent.csv", "w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(*(round(v, 3) if isinstance(v, float) else v for v in r.values()))
