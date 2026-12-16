"""Sensitivity to picking the worst visit from 17.
Condition on fixed leave-one-visit projections and sample the observed noise.
"""

from cmhide import source, data, write, losses, statekeys, array, compare, sample, np
from cmrace import dates
import sys


def generate():
    out = []
    table = {k: data("sap", k) for k in (0, 6)}
    for s in dates:
        models = {}
        records = []
        for k, a in table.items():
            t, x, y, sd, sec, j, g = a[a[:, 4] == s].T
            row = next(
                r
                for r in source(f"cmquiet_sap{k}.csv")
                if r["group"] == "plane" and r["omit"] == str(s)
            )
            ts = (t[:, None] + np.arange(-3, 4) * 2 / 7 / 1440).ravel()
            model = (
                losses(ts, array(row, statekeys), float(row["earth"]))
                .sum(0)
                .reshape(len(t), 7)
                .mean(1)
            )
            grp = j.astype(int)
            gain = compare(t, x, y, sd, grp, model)["plain"]
            assert abs(gain - float(row["test"])) < 0.001
            models["sap" + str(k)] = model
            out.append(
                dict(
                    visit=s,
                    mode="sap" + str(k),
                    sector=s,
                    shift=0,
                    n=len(t),
                    noise=sd[0],
                    plain=gain,
                    injected="",
                )
            )
        sample(models, records, t, x, grp)
        assert not any(v["shift"] == 0 for v in records)
        for v in records:
            out.append(
                dict(
                    visit=s,
                    **{
                        k: v[k]
                        for k in [
                            "mode",
                            "sector",
                            "shift",
                            "n",
                            "noise",
                            "plain",
                            "injected",
                        ]
                    },
                )
            )
        print(
            s,
            len(records) // 2,
            sum(v["sector"] == s for v in records) // 2,
            flush=True,
        )
        write("cmreplay.csv", out)


def analyze():
    obs = source("cmreplay.csv")
    details = []
    tests = []
    for label in ["sap6", "sap0"]:
        data1 = [r for r in obs if r["mode"] == label]
        for select in ("local", "similar", "all"):
            donor = []
            truth = []
            for s in dates:
                a = [v for v in data1 if int(v["visit"]) == s]
                first = next(v for v in a if int(v["shift"]) == 0)
                value = float(first["plain"])
                chosen = [
                    v
                    for v in a
                    if int(v["shift"])
                    and (
                        select == "all"
                        or (select == "local" and int(v["sector"]) == s)
                        or (
                            select == "similar"
                            and 0.9 <= float(v["noise"]) / float(first["noise"]) <= 1.1
                        )
                    )
                ]
                if not chosen:
                    break
                d = np.array(
                    [[float(v["plain"]), float(v["injected"])] for v in chosen]
                )
                truth.append(value)
                donor.append(d)
                details.append(
                    dict(
                        mode=label,
                        subset=select,
                        visit=s,
                        actual=value,
                        n=len(d),
                        plain_lower=sum(d[:, 0] <= value),
                        injected_lower=sum(d[:, 1] <= value),
                        plain_median=np.median(d[:, 0]),
                        injected_median=np.median(d[:, 1]),
                    )
                )
            if len(truth) != 17:
                print(label, select, "incomplete")
                continue
            v = np.array(truth)
            rng = np.random.default_rng(710054)
            q = np.array([a[rng.integers(len(a), size=50000)] for a in donor])
            for i, name in enumerate(["plain", "injected"]):
                h = q[:, :, i]
                total = h.sum(0)
                positive = (h > 0).sum(0)
                tail = 1 - np.prod([np.mean(a[:, i] > min(v)) for a in donor])
                rec = dict(
                    mode=label,
                    subset=select,
                    case=name,
                    worst=min(v),
                    total=v.sum(),
                    positive=sum(v > 0),
                    any_as_bad=tail,
                    second=np.sort(v)[1],
                    both_as_bad=tail
                    - sum(
                        np.mean(d[:, i] <= min(v))
                        * np.prod(
                            [
                                np.mean(o[:, i] > np.sort(v)[1])
                                for k, o in enumerate(donor)
                                if k != j
                            ]
                        )
                        for j, d in enumerate(donor)
                    ),
                    two_sum_lower=np.mean(
                        np.sort(h, axis=0)[:2].sum(0) <= np.sort(v)[:2].sum()
                    ),
                    two_below_26=np.mean((h <= v[dates.index(26)]).sum(0) >= 2),
                    sum_median=np.median(total),
                    sum_lower=np.mean(total <= v.sum()),
                    positive_median=np.median(positive),
                    positive_lower=np.mean(positive <= sum(v > 0)),
                )
                tests.append(rec)
                print(label, select, name, np.round(list(rec.values())[3:], 4))
    write("cmreplayvisits.csv", details)
    write("cmreplaytest.csv", tests)


if __name__ == "__main__":
    if "--summary" not in sys.argv:
        generate()
    analyze()
