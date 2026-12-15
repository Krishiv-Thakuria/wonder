"""Test frozen Keck velocity waves on separate APF nights.
The observed statistic is the signed projection on the predicted velocity, divided
by its block-sign randomization scale. All targets share the same signs by calendar block.
"""

import sys
from hashlib import sha256

from legorbit import Path, groups, high, known, low, np, project, sample, write

draws = 65536


def audit():
    assert (
        sha256(Path("legpred.csv").read_bytes()).hexdigest()
        == Path("legsha.txt").read_text().strip()
    )
    obs, prior = groups("legj.csv"), groups("legprior.csv")
    for ctrl in (False, True):
        tag = "legctrl" if ctrl else "leg"
        signals = groups(tag + "pred.csv")
        ranks = []
        for name, rows in signals.items():
            assert [int(r["rank"]) for r in rows] == [1, 2, 3, 4]
            ks = known(prior[name])
            old = [
                v
                for v in prior[name]
                if not (ctrl and v["status"] == "K" and float(v["period"]) in ks)
            ]
            t, w, q, y, s = sample(obs[name], old)
            ranks.append(
                min(
                    [
                        int(x["rank"])
                        for x in rows
                        if any(abs(float(x["period"]) / p - 1) < 0.002 for p in ks)
                    ],
                    default=5,
                )
            )
            for r in rows:
                p = float(r["period"])
                assert low <= p <= high and len(t) == int(r["n"])
                x = 2 * np.pi * t / p
                a = project(w[:, None] * np.column_stack([np.cos(x), np.sin(x)]), q)
                c = np.linalg.lstsq(a, y, rcond=None)[0]
                np.testing.assert_allclose(
                    c, [float(r["cos"]), float(r["sin"])], rtol=1e-6, atol=1e-7
                )
                model = a @ c
                assert (
                    abs(1 - np.sum((model - y) ** 2) / (y @ y) - float(r["power"]))
                    < 1.0e-7
                )
        print(
            tag,
            len(signals),
            sum(map(len, signals.values())),
            [ranks.count(i) for i in range(1, 6)],
        )


def points(data, r):
    t, w, q, y, s = data
    h = 2 * np.pi * t / float(r["period"])
    g = project(w * (float(r["cos"]) * np.cos(h) + float(r["sin"]) * np.sin(h)), q)
    return t, y, g


def stats(t, y, g):
    u = g * y
    block = np.floor(t / 28).astype(int)
    a, z = np.unique(block, return_inverse=True)
    sums = np.bincount(z, weights=u)
    norm = np.linalg.norm(sums)
    assert norm > 0
    half = len(t) // 2
    coef = u.sum() / (g @ g)
    score = u.sum() / norm
    valid = bool(
        1 / 3 <= coef <= 3
        and u[:half].sum() > 0
        and u[half:].sum() > 0
        and u.sum() > max(sums)
    )
    return dict(
        test_n=len(t),
        blocks=len(a),
        factor=coef,
        predict_gain=(2 * u.sum() - g @ g) / (y @ y),
        test_r=u.sum() / np.sqrt((g @ g) * (y @ y)),
        positive_blocks=sum(sums > 0),
        consistent=int(valid),
        stat=score,
    ), dict(zip(a, sums / norm))


def reference(allblocks):
    bins = sorted(set().union(*(v.keys() for v in allblocks)))
    a = np.array([[z.get(k, 0) for k in bins] for z in allblocks])
    rng = np.random.default_rng(187233)
    out = np.zeros((draws, len(a)))
    for j in range(0, draws, 1024):
        signs = rng.choice([-1.0, 1.0], size=(1024, len(bins)))
        out[j : j + 1024] = signs @ a.T
    return out


def test(ctrl):
    tag = "legctrl" if ctrl else "leg"
    stars = groups("legstars.csv")
    prior = groups("legprior.csv")
    obs = groups("legapf.csv")
    keck = groups("legj.csv")
    records = []
    blocks = []
    for name, rows in groups(tag + "pred.csv").items():
        dates = {int(x["day"]) for x in obs[name]}
        assert len(dates) == int(stars[name][0]["n_apf"])
        assert not dates & {int(x["day"]) + i for x in keck[name] for i in (-1, 0, 1)}
        ks = known(prior[name])
        old = [
            v
            for v in prior[name]
            if not (ctrl and v["status"] == "K" and float(v["period"]) in ks)
        ]
        data = sample(obs[name], old, "apf")
        for r in rows:
            props, b = stats(*points(data, r))
            hit = any(abs(float(r["period"]) / p - 1) < 0.002 for p in ks)
            records.append(dict(**r, known=int(hit), **props))
            blocks.append(b)
    sim = reference(blocks)
    maxima = sim.max(1)
    for j, r in enumerate(records):
        n = sum(maxima >= r["stat"] - 1.0e-10)
        r.update(
            local_ge=int(sum(sim[:, j] >= r["stat"] - 1.0e-10)),
            max_ge=int(n),
            passed=int(
                (n + 1) / (draws + 1) <= 0.05
                and r["consistent"]
                and r["predict_gain"] > 0
            ),
        )
    write(tag + "test.csv", records)
    write(tag + "max.csv", [dict(i=i + 1, value=v) for i, v in enumerate(maxima)])
    print(
        tag,
        len(records),
        "passes",
        sum(r["passed"] for r in records),
        "known",
        sum(r["known"] for r in records),
        "known passes",
        sum(r["known"] * r["passed"] for r in records),
    )
    for r in sorted(records, key=lambda x: -x["stat"])[:7]:
        print(
            r["name"],
            r["period"],
            round(r["stat"], 3),
            round(r["factor"], 2),
            r["local_ge"],
            r["max_ge"],
            r["passed"],
        )


if __name__ == "__main__":
    audit()
    if "--test" in sys.argv:
        test(True)
        test(False)
