"""Look for the part of the CM Dra fast flux unexplained by the two-minute measurements."""

from cmfast import (
    source,
    np,
    retrieve,
    ep,
    pb,
    array,
    statekeys,
    losses,
    mad,
    predict,
    write,
)
from cmwindow import load, e, p
from cmshape import residual, loss


def join(s, n):
    slow = next(v["name"] for v in source("cmdra_files.csv") if int(v["sector"]) == s)
    fast = slow.replace("-s_lc", "-a_fast-lc")
    t, y = load(slow)
    u, z, _, _ = retrieve(fast)
    z = 1e6 * (z[:, 0] / np.median(z[:, 0]) - 1.0)
    ix = np.searchsorted(u, t - 55 / 86400).clip(0, len(u) - 6)[:, None] + np.arange(6)
    align = 86400 * (u[ix] - t[:, None])
    ok = abs(align - np.arange(-50, 51, 20)).max(1) < 0.15
    t = t[ok]
    return t, y[ok, 1], u[ix[ok]], z[ix[ok]]


def estimate(t, y, z, c):
    a = z.mean(1)
    sep = abs((t - ep + pb / 4) % (pb / 2) - pb / 4)
    far = abs(t - c) > 1.0
    deep = (y < -200000) & far
    quiet = (sep > 0.06) & far
    scale = (np.median(a[deep]) - np.median(a[quiet])) / (
        np.median(y[deep]) - np.median(y[quiet])
    )
    ok = quiet[1:] & quiet[:-1] & (np.diff(t) < 2.1 / 1440)
    assert sum(deep) > 60 and sum(ok) > 3000
    x = np.diff(y)[ok]
    v = np.diff(a)[ok]
    # Estimate the fast change predictable from a given slow change.
    sig = mad(x, scale="normal")
    keep = abs(x) < 3.5 * sig
    w = keep * 1.0
    for _ in range(6):
        beta = np.sum(w * x * v) / np.sum(w * x * x)
        r = v - beta * x
        noise = mad(r, scale="normal") / np.sqrt(2)
        w = keep / np.sqrt(1 + (r / (2 * noise * np.sqrt(2))) ** 2)
    fine = mad(np.diff(z[quiet], axis=1).ravel(), scale="normal") / np.sqrt(2)
    return dict(
        n=len(t), outside=sum(ok), scale=scale, beta=beta, sigma=noise, intra=fine
    )


def measure(t, y, u, z, pr, row, event, sh):
    x = (t - event["peak"] - sh * pb) * 1440
    use = (abs(x) < 130) & (abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.047)
    if sum(use) < 48:
        return
    a = u[use] - sh * pb
    m = (
        losses(a.ravel(), array(row, statekeys), float(row["earth"]))
        .sum(0)
        .reshape(a.shape)
    )
    avg = m.mean(1)
    if sum(avg > 800) < 12 or sum(avg < 1) < 26:
        return
    # Only within-block contrasts are used here. Subtract all block means.
    fast = z[use]
    delta = fast - fast.mean(1, keepdims=True)
    model = m - avg[:, None]
    r = delta / pr["intra"]
    dm = pr["scale"] * model / pr["intra"]
    edge_amp = -np.sum(np.clip(r, -4, 4) * dm)
    edge_var = np.sum(dm**2)
    record = dict(
        shift=sh,
        star=event["star"],
        inside=sum(avg > 800),
        n=len(x[use]),
        edge=edge_amp,
        weight=edge_var,
    )
    # Shared-noise subtraction. Keep slope sensitivity at fixed, explicit offsets.
    dx = x[use] / 80
    bins = np.zeros(len(dx), int)
    for bump, key in [(0.0, "main"), (0.03, "high"), (-0.03, "low")]:
        b = pr["beta"] + bump
        signal = (pr["scale"] - b) * avg
        val = fast.mean(1) - b * y[use]

        def cost(res):
            return loss(residual(dx, res, pr["sigma"], bins)).sum()

        g0 = cost(val)
        record[key] = g0 - cost(val + signal)
        # Quadratic interpolation only for a descriptive relative amplitude.
        f = (cost(val - signal) - cost(val + signal)) / 4
        h = (cost(val - signal) + cost(val + signal) - 2 * g0) / 2
        record[key + "_slope"] = f
        record[key + "_curv"] = h
    return record


def run():
    row = source("cmshape.csv")[0]
    visits = {
        int(v["sector"]): int(v["cycle"])
        for v in source("cmwindow.csv")
        if int(v["sector"]) >= 52
    }
    visits[56] = 19
    points = []
    cal = []
    for s, n in sorted(visits.items()):
        t, y, u, z = join(s, n)
        pr = estimate(t, y, z, e + p * n)
        cal.append(dict(sector=s, **pr))
        events = list(predict(row, n))
        assert len(events) == 2
        shifts = 0
        for sh in range(-24, 25):
            pair = [measure(t, y, u, z, pr, row, b, sh) for b in events]
            if all(pair):
                points.extend(dict(sector=s, **v) for v in pair)
                shifts += 1
        print(s, round(pr["beta"], 4), round(pr["scale"], 4), shifts, flush=True)
    write("cmfinecal.csv", cal)
    write("cmfine.csv", points)


if __name__ == "__main__":
    run()
