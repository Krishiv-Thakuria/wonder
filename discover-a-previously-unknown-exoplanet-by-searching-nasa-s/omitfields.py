"""After the registered tests, quantify the effect of two independently diagnosed blends."""

from tesspredict import base, fold, read, write, trials, defaultdict, np
import sys

skip = ["211808055", "211825866"]


def replay():
    hosts = read(base / "twohosts.csv")
    groups = []
    for file in ("k2predictions.csv", "driftforecast.csv"):
        pairs = defaultdict(list)
        for r in read(base / file):
            pairs[r["epic"]].append(r)
        groups.append(pairs)

    def each():
        for row in hosts:
            k = row["epic"]
            peak = np.full((2, 2, 2, trials), -np.inf)
            for m in range(2):
                pred = groups[m][k]
                if not pred:
                    continue
                obs, events, z = fold(row, pred)
                for r, v in zip(obs, z):
                    j = int(int(r["sign"]) < 0)
                    peak[m, 1, j] = np.maximum(peak[m, 1, j], v)
                    if r["rank"] == "1":
                        peak[m, 0, j] = np.maximum(peak[m, 0, j], v)
            print(k, flush=True)
            yield k, peak

    return each()


def compare(stream):
    maxima = np.full((3, 2, 2, 2, trials), -np.inf)
    ids = set()
    for k, peak in stream:
        assert k not in ids
        ids.add(k)
        for j in range(3):
            if k not in skip[:j]:
                maxima[j] = np.maximum(maxima[j], peak)
    assert len(ids) == 126
    maxima[:, 1] = np.maximum(maxima[:, 0], maxima[:, 1])
    for i, prefix in enumerate(("mission", "extra")):
        original = read(base / (prefix + "max.csv"))
        ref = np.array(
            [
                [float(r[k]) for r in original]
                for k in ("first_dip", "first_rise", "all_dip", "all_rise")
            ]
        )
        np.testing.assert_array_equal(maxima[0, i].reshape(4, trials), ref)
    out = []
    for j in range(3):
        top, wide = maxima[j, 0].max(axis=1)
        both = maxima[j, 1, 1].max(axis=0)
        for l in range(trials):
            out.append(
                dict(
                    removed=j,
                    trial=l + 1,
                    primary=top[l],
                    broad=wide[l],
                    combined=both[l],
                )
            )
    write("omitfields.csv", out)
    return out


def report(rows):
    for j in range(3):
        sample = [r for r in rows if int(r["removed"]) == j]
        assert len(sample) == trials
        a = np.array(
            [[float(r[k]) for r in sample] for k in ["primary", "broad", "combined"]]
        )
        print(
            "omitted",
            j,
            "critical scores",
            np.sort(a, axis=1)[:, -409].round(3),
            "exceed K2-372 trial",
            sum(a[1] >= 3.2250468729221753),
        )


if __name__ == "__main__":
    report(
        read(base / "omitfields.csv") if "--offline" in sys.argv else compare(replay())
    )
