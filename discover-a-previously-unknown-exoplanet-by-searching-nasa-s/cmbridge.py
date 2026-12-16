"""Does including the early full-frame exposures help predict the omitted sector 26?"""

import cmcrossing as c
from unittest.mock import patch
from cmfirst import raw, template, calibrate, eclipse, blocks, e, p, reference, mad
from cmcrossing import np, source, write


def early(k):
    t, y, exp, _ = raw(15)
    assert exp == 30
    scale = calibrate(t, y, exp, template())[0]
    sep = abs(eclipse(t))
    good = (sep[:-1] > 0.07) & (sep[1:] > 0.07) & (np.diff(t) < 1.05 * exp / 1440)
    sigma = mad(np.diff(y[:, 0])[good], scale="normal") / np.sqrt(2)
    rows = []
    for j, (n, l, h, _) in enumerate(blocks(15)):
        x = (t - e - p * n) * 24
        mask = (x >= l) & (x <= h) & (sep > 0.047 + exp / 2880)
        u = t[mask]
        z = y[mask, 0].copy()
        if k:
            z -= reference(t, y, u, k)[:, 0]
        # Put QLP aperture depth in units of the two-minute series.
        rows.extend(
            (v, a, f / scale, sigma / scale, 15, j, 30 + j)
            for v, a, f in zip(u, (u - u.mean()) * 6, z - np.median(z))
        )
    assert len(rows) == 25
    return np.array(rows)


def mixed(b, a, light, q, sub=3, h=0.075):
    first = a[:, 4] == 15
    assert np.all(np.diff(first.astype(int)) <= 0)
    parts = []
    for s, m, ex in [(first, 41, 30), (~first, sub, 2)]:
        if s.any():
            phase = (np.arange(m) + 0.5) / m - 0.5
            parts.append((a[s, 0, None] + phase * ex / 1440).ravel())
    d = c.distances(b, np.concatenate(parts), c.start(b, q, h), h)
    flux = c.profile(b, d, q[-1], light)
    i = 41 * sum(first)
    return np.hstack(
        (
            flux[:, :i].reshape(2, -1, 41).mean(2),
            flux[:, i:].reshape(2, -1, sub).mean(2),
        )
    )


def run():
    results = []
    table = []
    for k in (6, 0):
        d = c.j.data("sap", k)
        a = np.vstack([early(k), d])
        sector = a[:, 4]
        base = c.loss(c.baseline(a))
        detrend = c.trends(a)
        for b in c.stars:
            light = c.stellar_light(b)
            for allow in (False, True):
                group = "tilt" if allow else "plane"
                for add in (False, True):
                    use = (sector != 26) & ((sector != 15) | add)
                    # Reuse exactly the same solver, substituting only the mixed integration.
                    with patch.object(c, "lightcurve", mixed):
                        gain, q, neval = c.search(b, a[use], light, allow)
                    model = mixed(b, a, light, q, 7)
                    assert (
                        np.max(
                            abs(
                                model[:, sector != 15] - c.lightcurve(b, d, light, q, 7)
                            )
                        )
                        < 0.001
                    )
                    diff = base - c.loss(detrend(model.sum(0)))
                    early26 = (sector == 26) & (a[:, 5] == 0)
                    late26 = (sector == 26) & (a[:, 5] == 1)
                    tag = dict(cycles=k, geometry=b.name, group=group, add15=int(add))
                    result = dict(
                        **tag,
                        nfev=neval,
                        train=gain,
                        other=diff[(sector != 26) & (sector != 15)].sum(),
                        s15=diff[sector == 15].sum(),
                        s26=diff[sector == 26].sum(),
                        first=diff[early26].sum(),
                        second=diff[late26].sum(),
                        **dict(zip(c.param, q)),
                        **dict(zip(c.statekeys, c.start(b, q))),
                    )
                    if k == 6 and not add:
                        r = next(
                            r
                            for r in source("cmcrossparts.csv")
                            if r["sample"] == "omit26"
                            and r["sector"] == "26"
                            and r["geometry"] == b.name
                            and r["group"] == group
                        )
                        assert abs(float(r["gain"]) - result["s26"]) < 0.03
                    print(
                        *tag.values(),
                        np.round(
                            [
                                result[v]
                                for v in ["s15", "s26", "first", "second", "other"]
                            ],
                            2,
                        ),
                        flush=True,
                    )
                    for s in np.unique(sector):
                        m = sector == s
                        table.append(
                            dict(
                                **tag,
                                sector=int(s),
                                n=m.sum(),
                                gain=diff[m].sum(),
                                peak=model[:, m].sum(0).max(),
                            )
                        )
                    results.append(result)
                    write("cmbridge.csv", results)
                    write("cmbridgeparts.csv", table)


if __name__ == "__main__":
    run()
