"""Can unrelated TESS variations hide the sector 26 dimming?

Reuse the actual binary phases, both intervals, gaps and independently predicted
shapes. Never adjust an event time or a depth to match a particular visit.
"""

from cmjoint import (
    np,
    source,
    load,
    pb,
    ep,
    p,
    e,
    mad,
    reference,
    write,
    array,
    statekeys,
    data,
)
from cmshape import losses, residual, loss


def compare(t, x, y, sig, groups, model):
    def test(z):
        return loss(residual(x, z, sig, groups))

    base = test(y)
    out = {}
    for tag, change in [
        ("plain", base - test(y + model)),
        ("injected", test(y - model) - base),
    ]:
        out[tag] = change.sum()
        out[tag + "_first"] = change[groups == 0].sum()
        out[tag + "_second"] = change[groups == 1].sum()
    return out


def predictions():
    models = {}
    records = []
    for channel, k in [("sap", 6), ("pdc", 6), ("sap", 0), ("pdc", 0)]:
        a = data(channel, k)
        a = a[a[:, 4] == 26]
        t, x, y, sd, s, j, g = a.T
        r = next(
            v
            for v in source(f"cmquiet_{channel}{k}.csv")
            if v["group"] == "plane" and v["omit"] == "26"
        )
        ts = (t[:, None] + np.arange(-3, 4) * 2 / 7 / 1440).ravel()
        model = (
            losses(ts, array(r, statekeys), float(r["earth"]))
            .sum(0)
            .reshape(len(t), 7)
            .mean(1)
        )
        result = compare(t, x, y, sd, j.astype(int), model)
        assert abs(result["plain"] - float(r["test"])) < 0.001
        rec = dict(
            mode=channel + str(k), sector=26, shift=0, n=len(t), noise=sd[0], **result
        )
        records.append(rec)
        models[rec["mode"]] = model
    return models, records, t, x, j.astype(int)


def sample(models, records, t, x, grp, local=None, keep_data=None):
    chunks = np.unique(grp)
    assert np.array_equal(chunks, np.arange(len(chunks)))
    for f in source("cmdra_files.csv"):
        s = int(f["sector"])
        if local is not None and local != s:
            continue
        u, y = load(f["name"])
        if not len(u):
            continue
        phase = np.abs((u - ep + pb / 4) % (pb / 2) - pb / 4)
        sig = mad(np.diff(y[phase > 0.064], axis=0), scale="normal", axis=0) / np.sqrt(
            2
        )
        other = abs((u - e + p / 2) % p - p / 2) > 0.66
        allowed = other & (phase > 0.047 + 1 / 1440)
        for n in range(
            int(np.floor((min(u) - min(t)) / pb)),
            int(np.ceil((max(u) - max(t)) / pb)) + 1,
        ):
            z = t + n * pb
            near = np.clip(np.searchsorted(u, z), 1, len(u) - 1)
            near -= (abs(u[near - 1] - z) < abs(u[near] - z)).astype(int)
            keep = (abs(u[near] - z) < 1.015 / 1440) & allowed[near]
            if not all(np.mean(keep[grp == k]) >= 0.95 for k in chunks):
                continue
            ix = near[keep]
            if len(np.unique(ix)) != len(ix):
                continue
            g = grp[keep]
            yy = y[ix]
            rr = np.empty_like(yy)
            for k in chunks:
                vals = reference(u[other], y[other], u[ix[g == k]], 6)
                if vals is None:
                    break
                rr[g == k] = vals
            else:
                for label, model in models.items():
                    c = int(label.startswith("sap"))
                    v = yy[:, c] - rr[:, c] if label[-1] == "6" else yy[:, c]
                    v = v - np.array([np.median(v[g == k]) for k in chunks])[g]
                    sd = np.full(len(ix), sig[c])
                    if keep_data is not None:
                        keep_data(n, keep, v, sd)
                    r = compare(t[keep], x[keep], v, sd, g, model[keep])
                    records.append(
                        dict(
                            mode=label, sector=s, shift=n, n=len(ix), noise=sig[c], **r
                        )
                    )


def summary(table):
    out = []
    for label in ["sap6", "pdc6", "sap0", "pdc0"]:
        v = [r for r in table if r["mode"] == label]
        first = next(r for r in v if int(r["shift"]) == 0)
        for group in ["local", "all", "similar"]:
            rows = [
                r
                for r in v
                if int(r["shift"]) != 0
                and (
                    group == "all"
                    or (group == "local" and int(r["sector"]) == 26)
                    or (
                        group == "similar"
                        and 0.9 <= float(r["noise"]) / float(first["noise"]) <= 1.1
                    )
                )
            ]
            for part in ["", "_first", "_second"]:
                obs = float(first["plain" + part])
                values = [
                    np.array([float(r[w + part]) for r in rows])
                    for w in ["plain", "injected"]
                ]
                for method, q in zip(["plain", "injected"], values):
                    out.append(
                        dict(
                            mode=label,
                            subset=group,
                            interval=part[1:] or "both",
                            method=method,
                            measured=obs,
                            n=len(q),
                            le_actual=sum(q <= obs),
                            le_zero=sum(q <= 0),
                            bottom=q.min(),
                            p05=np.quantile(q, 0.05),
                            median=np.median(q),
                            p95=np.quantile(q, 0.95),
                        )
                    )
                    if not part:
                        print(
                            label,
                            group,
                            method,
                            round(obs, 1),
                            len(q),
                            sum(q <= obs),
                            sum(q <= 0),
                            np.round(np.quantile(q, [0.05, 0.5, 0.95]), 1),
                        )
    write("cmhideranks.csv", out)


if __name__ == "__main__":
    models, records, t, x, grp = predictions()
    sample(models, records, t, x, grp)
    write("cmhide.csv", records)
    summary(records)
