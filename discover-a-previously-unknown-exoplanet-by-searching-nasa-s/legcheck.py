"""Score locked Keck waves on additional nights at other observatories.
No search or re-phasing. Use per-channel offsets and a common stellar trend.
"""

import sys
from hashlib import sha256

from legdace import base
from legorbit import basis, groups, known, np, orth, project, write
from legtest import draws, points, reference, stats


def model(obs, prior):
    t, rv, e, c = np.array(
        [[r[k] for k in ("t", "rv", "err", "channel")] for r in obs], float
    ).T
    assert np.isfinite(t + rv + e).all() and (np.diff(t) >= 0).all()
    # Center channels before large systemic offsets enter linear algebra.
    offsets = []
    for channel in np.unique(c):
        mask = c == channel
        assert sum(mask) >= 6
        rv[mask] -= np.median(rv[mask])
        offsets.append(mask)
    x = np.column_stack([basis(t, prior)[:, 1:], *offsets])
    w0 = 1 / np.hypot(e, 2.0)
    w = w0.copy()
    for _ in range(3):
        q = orth(w[:, None] * x)
        z = project(w * rv, q) / w * w0
        scale = max(1.0, 1.4826 * np.median(abs(z - np.median(z))))
        w = w0 * np.minimum(1.0, 4.5 * scale / np.maximum(abs(z), 1e-10))
    q = orth(w[:, None] * x)
    if len(t) - q.shape[1] < 10:
        return None
    return t, w, q, project(w * rv, q), c


def analyze(ctrl):
    tag = "legctrl" if ctrl else "leg"
    assert (
        sha256((base / "legpred.csv").read_bytes()).hexdigest()
        == (base / "legsha.txt").read_text().strip()
    )
    observations = groups("legvisit.csv")
    keck, apf = [groups(base / x) for x in ("legj.csv", "legapf.csv")]
    prior = groups(base / "legprior.csv")
    comparison = {
        (x["name"], x["rank"]): x
        for rs in groups(base / (tag + "test.csv")).values()
        for x in rs
    }
    results = []
    blocks = []
    for k, pred in groups(base / (tag + "pred.csv")).items():
        rows = observations[k]
        if not rows:
            continue
        d = {int(r["day"]) for r in rows}
        assert len(d) >= 30 and max(d) - min(d) >= 365
        assert not d & {int(r["day"]) + i for r in keck[k] + apf[k] for i in (-1, 0, 1)}
        assert len({int(float(x["t"]) // 28) for x in rows}) >= 10
        periods = known(prior[k])
        remain = [
            x
            for x in prior[k]
            if not (ctrl and x["status"] == "K" and float(x["period"]) in periods)
        ]
        sample = model(rows, remain)
        if sample is None:
            continue
        t, w, q, y, c = sample
        for r in pred:
            t, _, g = points(sample, r)
            test, b = stats(t, y, g)
            match = int(any(abs(float(r["period"]) / p - 1) < 0.002 for p in periods))
            a = comparison[k, r["rank"]]
            assert a["period"] == r["period"]
            results.append(
                dict(
                    name=k,
                    rank=r["rank"],
                    period=r["period"],
                    amplitude=r["amplitude"],
                    known=match,
                    nights=len(d),
                    df=len(t) - q.shape[1],
                    channels=len(set(c)),
                    **test,
                    apf_factor=a["factor"],
                    apf_stat=a["stat"],
                    apf_consistent=a["consistent"],
                    apf_gain=a["predict_gain"],
                )
            )
            blocks.append(b)
    if not blocks:
        raise RuntimeError("Missing targets")
    sim = reference(blocks)
    maxima = sim.max(1)
    subset = np.array(
        [
            not ctrl and v["apf_consistent"] == "1" and float(v["apf_gain"]) > 0
            for v in results
        ]
    )
    small = sim[:, subset].max(1) if any(subset) else None
    cut = 0.05 if ctrl else 0.025
    for j, r in enumerate(results):
        n = int(sum(maxima >= r["stat"] - 1e-10))
        m = int(sum(small >= r["stat"] - 1e-10)) if subset[j] else draws
        r.update(
            restricted_ge=m if subset[j] else "",
            local_ge=int(sum(sim[:, j] >= r["stat"] - 1e-10)),
            max_ge=n,
            passed=int(
                (min(n, m) + 1) / (draws + 1) <= cut
                and r["consistent"]
                and r["predict_gain"] > 0
            ),
        )
    write(tag + "check.csv", results)
    print(
        tag,
        len(results),
        len(set(v["name"] for v in results)),
        sum(v["known"] for v in results),
        sum(v["passed"] for v in results),
        sum(v["passed"] * v["known"] for v in results),
        np.quantile(maxima, 0.95),
    )
    for r in sorted(results, key=lambda x: -x["stat"])[:7]:
        print(
            r["name"],
            round(float(r["period"]), 5),
            round(r["stat"], 2),
            r["max_ge"],
            round(r["factor"], 3),
            r["passed"],
            r["known"],
        )


if __name__ == "__main__":
    if "--controls" in sys.argv:
        analyze(True)
    else:
        analyze(False)
