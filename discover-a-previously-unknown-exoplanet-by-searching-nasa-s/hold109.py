"""Evaluate fixed training predictions in reserved sectors, including a survey-wide shift test."""

from scan109 import D, tick, np, clean, profile, base, write, read
from compact109 import sector
from collections import defaultdict

trials = 8192


def score(sums, n):
    return sums / np.sqrt(np.maximum(1, n))[..., None]


def one(row, pred):
    values = []
    used = []
    records = []
    for name in row["test"].split():
        a = clean(row, name)
        if a is None:
            continue
        t, y = a
        s = sector(name)
        # Use a common number of days of phase offset per sector across the whole sample.
        rng = np.random.default_rng(1233197 + s)
        offset = np.r_[0.0, rng.uniform(0.0, 27.0, trials)]
        start = np.floor(t[0])
        times = np.arange(start, t[-1] + tick, tick)
        profiles = {d: profile(t, y, times, d) for d in D}
        stats = np.zeros((len(pred), len(offset), 3))
        for i, r in enumerate(pred):
            p, e, d = [float(r[k]) for k in ("period", "epoch", "width")]
            first = (e + offset - start) % p
            prof = profiles[d]
            for j in range(0, 1 + int((times[-1] - start + tick) / p)):
                ids = np.rint((first + j * p) / tick).astype(int)
                use = ids < len(times)
                v = int(r["sign"]) * prof[ids[use]]
                valid = (v != 0).any(axis=1)
                stats[i, use, :2] += v
                stats[i, use, 2] += valid
                if use[0] and valid[0]:
                    records.append(
                        dict(
                            tic=r["tic"],
                            sign=r["sign"],
                            rank=r["rank"],
                            period=p,
                            sector=s,
                            time=times[ids[0]],
                            corrected_z=v[0, 0],
                            raw_z=v[0, 1],
                        )
                    )
        values.append(stats)
        used.append(s)
    assert len(values) >= 2, row["tic"]
    values = np.array(values)
    overall = values.sum(axis=0)
    both = score(overall[:, :, :2], overall[:, :, 2])
    weak = both.min(axis=-1)
    left = overall[None, :, 0, :] - values[:, :, 0, :]
    worst = score(left[:, :, :2], left[:, :, 2]).min(axis=(0, 2))
    count = (values[:, :, 0, 2] > 0).sum(axis=0)
    out = []
    for i, r in enumerate(pred):
        out.append(
            dict(
                **r,
                available=len(used),
                sectors=count[i],
                cycles=int(overall[i, 0, 2]),
                corrected=both[i, 0, 0],
                raw=both[i, 0, 1],
                weak=weak[i, 0],
                omit_sector=worst[i],
                own=sum(weak[i, 1:] >= weak[i, 0]),
            )
        )
    return out, records, weak[:, 1:]


def evaluate(rows, predictions, label):
    groups = defaultdict(list)
    for r in predictions:
        groups[r["tic"]].append(r)
    result, records = [], []
    maxima = np.full((2, 2, trials), -np.inf)
    for row in rows:
        k = row["tic"]
        pred = groups[k]
        assert len(pred) == 12
        res, rec, draws = one(row, pred)
        result.extend(res)
        records.extend(rec)
        for r, v in zip(pred, draws):
            j = int(int(r["sign"]) < 0)
            maxima[1, j] = np.maximum(maxima[1, j], v)
            if int(r["rank"]) == 1:
                maxima[0, j] = np.maximum(maxima[0, j], v)
        print(k, max(r["weak"] for r in res), flush=True)
    for r in result:
        r["first_exceed"] = (
            int(sum(maxima[0].max(axis=0) >= r["weak"])) if int(r["rank"]) == 1 else ""
        )
        r["all_exceed"] = int(sum(maxima[1].max(axis=0) >= r["weak"]))
        cover = (
            r["cycles"] >= 6
            and r["sectors"] >= 3
            and r["omit_sector"] >= 2
            and r["weak"] >= 3
        )
        r["primary_pass"] = int(
            cover
            and int(r["rank"]) == 1
            and (1 + r["first_exceed"]) / (trials + 1) <= 0.05
        )
        r["wide_pass"] = int(cover and (1 + r["all_exceed"]) / (trials + 1) <= 0.05)
    result.sort(key=lambda v: -v["weak"])
    write("held" + label + ".csv", result)
    write("events" + label + ".csv", records)
    write(
        "shifts" + label + ".csv",
        [
            dict(draw=j + 1, first_dip=a, first_rise=b, all_dip=c, all_rise=d)
            for j, (a, b, c, d) in enumerate(maxima.reshape(4, trials).T)
        ],
    )
    print(
        "passed",
        sum(r["primary_pass"] for r in result),
        sum(r["wide_pass"] for r in result),
    )
    return result


if __name__ == "__main__":
    evaluate(read(base / "sample109.csv"), read(base / "predictions109.csv"), "109")
