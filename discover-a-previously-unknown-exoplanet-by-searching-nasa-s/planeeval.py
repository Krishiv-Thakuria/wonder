"""Evaluate each proposed trajectory at locked times, keeping both baseline choices."""

from planescan import fields, read, write, profile, D, tick, np
import sys

draws = 16384
columns = ["pdc", "sap", "pdc_line", "sap_line"]


def positions(pix, epoch, p, phase):
    t0 = pix[0] - 0.5
    n = np.ceil((t0 - epoch) / p - phase)
    first = epoch + (n + phase) * p
    for j in range(1 + int(len(pix) / p)):
        ids = np.floor(first + p * j + 0.5).astype(int) - pix[0]
        where = np.flatnonzero((ids >= 0) & (ids < len(pix)))
        if len(where):
            yield where, ids[where]


def evaluation(v, rows, part, ignore=None):
    ne = draws if part == "test" else 0
    total = np.zeros((len(rows), 1 + ne, 5))
    per = []
    events = []
    for name in v[part].split():
        result = profile(v, name, ignore)
        if result is None:
            continue
        s, pix, z, f = result
        rng = np.random.default_rng(56101 + s)
        offset = np.r_[0.0, rng.uniform(size=ne)]
        here = np.zeros((len(rows), 5))
        for j, r in enumerate(rows):
            b = list(D).index(float(r["width"]))
            p = float(r["period"]) / tick
            epoch = round(float(r["epoch"]) / tick)
            sign = int(r["sign"])
            for where, ix in positions(pix, epoch, p, offset):
                signals = z[b, ix, :].astype(float) * sign
                present = (signals[:, :2] != 0).any(1)
                total[j, where, :4] += signals
                total[j, where, 4] += present
                if where[0] == 0 and present[0]:
                    here[j, :4] += signals[0]
                    here[j, 4] += 1
                    events.append(
                        dict(
                            tic=v["tic"],
                            sign=sign,
                            rank=r["rank"],
                            sector=s,
                            time=pix[ix[0]] * tick,
                            **dict(zip(columns, signals[0])),
                            **{
                                "depth_" + k: y * sign
                                for k, y in zip(columns, f[b, ix[0], :4])
                            },
                        )
                    )
        per.append(here)
    per = np.stack(per)
    assert np.allclose(per.sum(0), total[:, 0])
    scores = total[:, :, :4] / np.sqrt(np.maximum(1, total[:, :, 4:]))
    weak = scores[:, :, :2].min(2)
    out = []
    for j, r in enumerate(rows):
        actual = total[j, 0]
        left = actual - per[:, j]
        omit = (left[:, :2] / np.sqrt(np.maximum(1, left[:, 4:]))).min()
        n = int(actual[4])
        sectors = sum(per[:, j, 4] > 0)
        positive = [
            e
            for e in events
            if e["rank"] == r["rank"]
            and int(e["sign"]) == int(r["sign"])
            and min(e["pdc"], e["sap"]) > 0
        ]
        q = len(set(e["sector"] for e in positive))
        if not ne:
            assert (
                n == int(r["n"])
                and abs(scores[j, 0, :2].mean() - float(r["score"])) < 2e-4
            ), (n, r, scores[j, 0])
        z = dict(
            **r,
            windows=n,
            sectors=int(sectors),
            positive=len(positive),
            positive_sectors=q,
            omit=omit,
            weak=weak[j, 0],
            **dict(zip(columns, scores[j, 0])),
        )
        if ne:
            ref = weak[:, 1:].max(0)
            count = int(np.sum(ref >= weak[j, 0]))
            own = int(np.sum(weak[j, 1:] >= weak[j, 0]))
            basic = (
                q >= 2
                and len(positive) >= 3
                and n >= 4
                and weak[j, 0] >= 3.5
                and omit >= 2
                and min(scores[j, 0, 2:]) >= 2
            )
            z.update(
                own=own,
                field_ge=count,
                basic=int(basic),
                passed=int(basic and (count + 1) * 30 <= 0.05 * (ne + 1)),
            )
        out.append(z)
    return out, events, weak[:, 1:]


def key(r):
    return r["tic"], int(r["sign"]), int(r["rank"])


def run(tag, part):
    data = read("plane" + tag + ".csv")
    out, records, ref = [], [], []
    for v in fields():
        rows = [r for r in data if r["tic"] == v["tic"]]
        if not rows:
            continue
        ignore = float(rows[0]["catalog_p"]) if tag == "control" else None
        res, ev, scores = evaluation(v, rows, part, ignore)
        out += res
        records += ev
        if part == "test":
            current = scores.max(0)
            for j, x in enumerate(np.sort(current)[::-1][:60], 1):
                ref.append(dict(tic=v["tic"], rank=j, maximum=x))
        print(v["tic"], len(ev), round(max(r["weak"] for r in res), 3), flush=True)
    prefix = "plane" + ("control" if tag == "control" else "") + part
    write(prefix + ".csv", out)
    write(prefix + "events.csv", records)
    if ref:
        write(prefix + "tail.csv", ref)


if __name__ == "__main__":
    run(
        "control" if "--controls" in sys.argv else "pred",
        "test" if "--test" in sys.argv else "train",
    )
