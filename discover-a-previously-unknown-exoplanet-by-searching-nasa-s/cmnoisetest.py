"""Compare fixed-shape scores with all eligible dates at the same stellar phases."""

from cmnoise import np, source, write, sets, methods
from collections import defaultdict


def run():
    seed = np.random.default_rng(6828)
    data = defaultdict(lambda: defaultdict(list))
    for r in source("cmnoiserows.csv"):
        data[int(r["sector"]), r["method"], r["name"]][int(r["shift"])].append(r)
    out = []
    pooled = []
    for method in methods:
        contributions = []
        trials = []
        all_gains = []
        for (s, m, label), groups in data.items():
            if m != method:
                continue

            def total(rows, key):
                assert len(rows) == 2 and {v["part"] for v in rows} == {"0", "1"}
                return sum(float(v[key]) for v in rows)

            info = total(groups[0], "info")
            order = [0] + [
                q
                for q in sorted(groups)
                if q and 0.90 <= total(groups[q], "info") / info <= 1.15
            ]
            I = np.array([total(groups[q], "info") for q in order])
            U = np.array([total(groups[q], "num") for q in order])
            z = U / np.sqrt(I)
            gains = 2 * U - I
            # If a deficit exactly equal to the model were inserted into
            # another block, its projection U would increase by I.
            reach = (2 * U[1:] + I[1:] <= gains[0]).sum() if m != "guarded" else ""
            out.append(
                dict(
                    sector=s,
                    name=label,
                    method=method,
                    n=len(order),
                    rank=int(sum(z >= z[0])),
                    norm=info,
                    product=U[0],
                    scale=U[0] / info,
                    error=1 / np.sqrt(info),
                    score=z[0],
                    gain=gains[0],
                    first=groups[0][0]["gain"],
                    second=groups[0][1]["gain"],
                    weak_injected=reach,
                    control_rms=np.sqrt(np.mean(z[1:] ** 2)),
                    min_control=min(z[1:]),
                    max_control=max(z[1:]),
                )
            )
            if s in sets["test"]:
                contributions.append((I[0], U[0]))
                all_gains.append(gains)
                j = seed.integers(len(z), size=131072)
                trials.append(np.column_stack([I[j], U[j]]))
        assert len(trials) == 7
        i, u = np.sum(contributions, axis=0)
        score = u / np.sqrt(i)
        x, y = np.sum(trials, axis=0).T
        results = y / np.sqrt(x)
        gains = [2 * b - a for a, b in contributions]

        def totals(v):
            a = np.array([0.0])
            for b in v:
                a = np.add.outer(a, b).ravel()
            return np.sort(a)

        left = totals(all_gains[:3])
        right = totals(all_gains[3:])
        reaches = np.sum(
            len(right) - np.searchsorted(right, sum(gains) - left - 1.0e-7)
        )
        assert reaches >= 1
        row = dict(
            pairs=len(left) * len(right),
            gain_matches=reaches,
            all_positive=np.prod([sum(v > 0) for v in all_gains]),
            method=method,
            gain=sum(gains),
            min_omit=sum(gains) - max(gains),
            positive=sum(x > 0 for x in gains),
            scale=u / i,
            error=1 / np.sqrt(i),
            score=score,
            draws=len(results),
            higher=sum(results >= score - 1e-8),
            max_draw=max(results),
        )
        pooled.append(row)
        print(method, row, flush=True)
    write("cmnoisevisits.csv", out)
    write("cmnoisepooled.csv", pooled)


if __name__ == "__main__":
    run()
