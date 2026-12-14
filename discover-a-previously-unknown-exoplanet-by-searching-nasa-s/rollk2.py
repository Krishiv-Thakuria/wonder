"""Are apparent K2 transits repeated at the spacecraft's roll correction timescale?"""

from k2search import (
    read,
    write,
    base,
    np,
    Path,
    widths,
    tick,
    name,
    extract,
    fits,
    blocks_for,
    analyze,
)
from collections import Counter
import sys


def thrusters(k, c):
    with fits.open(name(k, c)) as hd:
        a = hd[1].data
        x = a["CADENCENO"].astype(int)
        t = a["TIME"].astype(float) - 2167
        spacecraft = t - a["TIMECORR"]
        good = np.isfinite(spacecraft)
        elapsed = np.polyfit(x[good], spacecraft[good], 1)[0]
        flag = (a["SAP_QUALITY"] & 1048576) > 0
        q = x[flag]
        hist = np.bincount(q % 12, minlength=12)
        info = dict(
            epic=k,
            campaign=c,
            channel=hd[0].header["CHANNEL"],
            cadence_days=elapsed,
            flag_count=len(q),
            mode=int(np.argmax(hist)),
            mode_count=int(hist.max()),
            twelve=int((np.diff(q) == 12).sum()),
        )
        return info


def find(row):
    k = row["epic"]
    f = Path("k2results", k + ".csv")
    if f.exists():
        return read(f)
    a, _, _ = analyze(row)
    return a


def evaluate(row, predictions):
    k = row["epic"]
    meta = [thrusters(k, int(c)) for c in row["campaigns"].split()]
    a = {}
    for rec in meta:
        c = rec["campaign"]
        series, _ = extract(row, c)
        if series is not None:
            a[c] = series
    if not predictions:
        return [], meta, []
    origin = np.floor(min(v[0][0] for v in a.values())) - 1
    blocks = blocks_for(a, origin)
    roll = 12 * np.median([v["cadence_days"] for v in meta])
    summary = []
    detail = []
    for pred in predictions:
        if int(pred["rank"]) != 1:
            continue
        p, e, w = [float(pred[key]) for key in ("period", "epoch", "width")]
        sign = int(pred["sign"])
        multiple = round(p / roll)
        mismatch = p / (multiple * roll) - 1
        offset = np.arange(multiple) * roll
        # Use both off-clock half steps and full steps at the same number of cadences.
        clipped = []
        width = np.argmin(abs(widths - w))
        for j, dt in enumerate(np.arange(2 * len(offset)) * (roll / 2)):
            v = []
            phi = (e + dt - origin) % p
            for block in blocks:
                z = block["combo"][width]
                top = 1 + int((block["ts"][-1] - origin) / p)
                ids = (
                    np.floor((phi + np.arange(top) * p) / tick + 0.5).astype(int)
                    - block["start"]
                )
                scores = z[ids[(ids >= 0) & (ids < len(z))]]
                v.extend(scores[scores != 0] * sign)
            score = sum(v) / np.sqrt(max(len(v), 1))
            clipped.append(score)
            detail.append(
                dict(
                    epic=k,
                    sign=sign,
                    step=j,
                    offset_days=dt,
                    events=len(v),
                    score=score,
                )
            )
        assert abs(clipped[0] - float(pred["k2_score"])) < 2e-5
        summary.append(
            dict(
                epic=k,
                sign=sign,
                period=p,
                epoch=e,
                width=w,
                score=clipped[0],
                multiple=multiple,
                rel_offset=mismatch,
                near=int(abs(mismatch) < 0.002),
                whole_min=min(clipped[2::2]),
                whole_median=np.median(clipped[2::2]),
                whole_max=max(clipped[2::2]),
                half_median=np.median(clipped[1::2]),
            )
        )
    return summary, meta, detail


if __name__ == "__main__":
    n = 31 if "--all" not in sys.argv else 126
    choices = read(base / "twohosts.csv")[:n]
    pref = "roll" + str(n)
    data = []
    context = []
    offsets = []
    fixed = base / "k2predictions.csv"
    sealed = read(fixed) if fixed.exists() else []
    for row in choices:
        pred = [r for r in sealed if r["epic"] == row["epic"]] if sealed else find(row)
        result, times, ds = evaluate(row, pred)
        data.extend(result)
        context.extend(times)
        offsets.extend(ds)
    write(pref + ".csv", data)
    write(pref + "meta.csv", context)
    write(pref + "offsets.csv", offsets)
    for s in (1, -1):
        group = [v for v in data if v["sign"] == s]
        print(
            s,
            len(group),
            sum(v["near"] for v in group),
            Counter(v["near"] for v in group if v["score"] >= 8),
        )
        for r in sorted(group, key=lambda v: -v["score"])[:7]:
            print(
                r["epic"],
                round(r["period"], 5),
                *(
                    round(r[k], 2)
                    for k in [
                        "score",
                        "whole_min",
                        "whole_median",
                        "whole_max",
                        "half_median",
                    ]
                ),
            )
