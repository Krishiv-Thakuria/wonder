"""Recalculate 216 comparisons using direct sky positions at the observed timestamps."""

from cmjudge import (
    source,
    bins,
    draws,
    pb,
    ab,
    pi,
    phase_clean,
    fetch,
    ref,
    windows,
    write,
    np,
    shifts,
)


def test():
    a = phase_clean(fetch("test")[0])
    peaks = np.array([float(v["score"]) for v in source("cmdra_maximum.csv")])
    assert len(peaks) == draws
    rows = source("cmdra_held.csv")
    pred = source("cmdra_predictions.csv")
    assert len(rows) == 3 * len(pred) == 216
    keys = lambda v: (v["way"], v["sign"], v["rank"])
    forecasts = {keys(r): r for r in pred}
    for i, v in enumerate(rows):
        f = forecasts[keys(v)]
        way, sign = int(v["way"]), int(v["sign"])
        p, e = float(v["p"]), float(v["e"])
        assert e == float(f["e"]) and float(v["drift"]) in [0.0, -0.32, 0.32]
        np.testing.assert_allclose(
            p,
            float(f["p"]) * (1 + float(f["d"]) * float(v["drift"]) / 1200),
            atol=1.0e-10,
            rtol=0,
        )
        records = []
        n = 0
        for sec, t, y, sig in a:
            x = ab * (p / pb) ** (2 / 3) * np.sin(2 * pi * (t - e) / p)
            # Near-side crossing. Use separate sky-coordinate formula.
            z = np.cos(2 * pi * (t - e) / p) > 0
            from cmclean import ep, ratio

            star = ab * np.sin(2 * pi * (t - ep) / pb)
            u = z & (abs(x + way * ratio[0] * star) < 0.210)
            if way:
                u |= z & (abs(x - way * ratio[1] * star) < 0.210)
            w = 1000 / sig.mean()
            raw = np.clip(-sign * y[u] / sig, -4, 4).sum(0) * w
            records.append([*raw, u.sum() * w**2])
            n += u.sum()
        assert n == int(v["samples"])
        values = np.array(records)

        def combine(z):
            total = z.sum(0)
            return min(total[:2]) / np.sqrt(max(1.0e-8, total[2]))

        weak = min(combine(np.delete(values, j, axis=0)) for j in range(len(a)))
        adequate = sum(values[:, 2] > 1)
        stat = min(combine(values), weak + 1.4) if adequate >= 4 else -1.0e5
        assert adequate == int(v["sectors"])
        np.testing.assert_allclose(stat, float(v["score"]), atol=2.0e-6)
        ng = (peaks >= float(v["score"])).sum()
        assert ng == int(v["ge"])
        ok = (
            (1 + ng) / (1 + draws) <= 0.05
            and stat >= 4.5
            and weak >= 3.2
            and int(v["cycles"]) >= 4
            and sum(np.min(values[:, :2], axis=1) > 0) >= 0.65 * adequate
        )
        assert int(ok) == int(v["passed"])
    print("Verified all", len(rows), "passes", sum(int(v["passed"]) for v in rows))


def trace():
    out = []
    for phase in ["search", "test"]:
        a = phase_clean(fetch(phase)[0])
        for r in source("cmdra_predictions.csv"):
            if r["sign"] != "1" or r["rank"] != "1" or r["way"] == "0":
                continue
            p, e, way = float(r["p"]), float(r["e"]), int(r["way"])
            for sec, t, y, sig in a:
                m = list(windows(t, p, e, way))
                u = m[0] | m[1]
                b = shifts(t, y, sig, p, e, way)
                # Compare the measured signal with typical scatter in phase
                # at the same period for that sector. Descriptive only.
                width = sig.mean()
                ok = b[2] * width**2 / 1.0e6 >= 10.0
                random = b[:2, ok].mean(0) / np.sqrt(b[2, ok])
                low, high = (
                    np.percentile(random, [16, 84]) if len(random) else (np.nan, np.nan)
                )
                contrast = (
                    (b[0, 0] + b[1, 0]) * 0.5 / np.sqrt(b[2, 0]) if u.sum() else np.nan
                )
                out.append(
                    dict(
                        way=way,
                        phase=phase,
                        sector=sec,
                        first=sum(m[0]),
                        second=sum(m[1]),
                        both=sum(u),
                        y1=-np.mean(y[u, 0]) if u.sum() else np.nan,
                        y2=-np.mean(y[u, 1]) if u.sum() else np.nan,
                        score=contrast,
                        lo=low,
                        hi=high,
                    )
                )
    write("cmtrace.csv", out)


if __name__ == "__main__":
    test()
    trace()
