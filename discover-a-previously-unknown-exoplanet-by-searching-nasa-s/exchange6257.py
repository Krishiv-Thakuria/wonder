"""Apply the top unadjusted blind searches to the other sectors and shift every sector's clock."""

from broad6257 import fields, clocks, clean, np, write, sys
import csv


def timing_table(g, kind):
    rows = list(csv.DictReader(open("bls6257_" + g + "_" + kind + ".csv")))
    return [r for r in rows if r["rank"] != ">100"]


def test(rows, data, shifts):
    m = len(rows)
    score = np.zeros((m, shifts.shape[1]))
    den = np.zeros_like(score)
    npts = np.zeros(m)
    for (t, y, s), offset in zip(data, shifts):
        w = 1 / s[0] ** 2
        y = y - y.mean()
        for i, r in enumerate(rows):
            p, e, h = [float(r[k]) for k in ("period", "epoch", "width")]
            phase = (t - e + h / 2) % p
            order = np.argsort(phase)
            ph = phase[order]
            x = np.r_[ph, ph + p]
            cumul = np.r_[0.0, np.cumsum(np.tile(y[order], 2))]
            a = offset % p
            j, k = np.searchsorted(x, [a, a + h])
            count = k - j
            score[i] -= int(r["sign"]) * w * (cumul[k] - cumul[j])
            den[i] += w * count * (1 - count / len(t))
            npts[i] += count[0]
    score /= np.sqrt(np.maximum(den, 1e-20))
    return score, npts


def run(kind, g, trials):
    col = int(kind == "raw")
    other = "qlp" if g == "spoc" else "spoc"
    data = [clean(f, other, col).T for f in fields(other)]
    rows = timing_table(g, kind)
    rng = np.random.default_rng(62571231 + int(g == "spoc"))
    shifts = np.zeros((len(data), trials + 1))
    for j, (t, _, _) in enumerate(data):
        shifts[j, 1:] = rng.uniform(0, np.ptp(t), trials)
    a, n = test(rows, data, shifts)
    result = []
    for i, r in enumerate(rows):
        key = (r["sign"], r["rank"])
        same = np.array([v["sign"] == key[0] for v in rows])
        mask = a[:, 0] > a[i, 0]
        result.append(
            dict(
                **r,
                test=other,
                held=a[i, 0],
                bins=int(n[i]),
                rank_held=1 + sum(mask & same),
                rank_both=1 + sum(mask),
                shift_single=sum(a[i, 1:] >= a[i, 0]),
                shift_same=sum(a[same, 1:].max(0) >= a[i, 0]),
                shift_all=sum(a[:, 1:].max(0) >= a[i, 0]),
                trials=trials,
            )
        )
    result.sort(key=lambda r: -r["held"])
    for i, v in enumerate(result):
        if i < 2 or abs(float(v["period"]) / clocks[0][0] - 1) < 0.001:
            print(
                kind,
                g,
                v["sign"],
                v["rank"],
                v["period"],
                round(v["held"], 3),
                v["rank_both"],
                v["shift_single"],
                v["shift_same"],
                v["shift_all"],
                flush=True,
            )
    return result


if __name__ == "__main__":
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 4096
    for kind in sys.argv[2:] or ["corr", "raw"]:
        rows = run(kind, "spoc", trials) + run(kind, "qlp", trials)
        write("exchange6257_" + kind + ".csv", rows)
