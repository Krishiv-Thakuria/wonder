"""How often does the same clock search recover a reported planet from scratch?"""

from k2search import read, base, write, Path, np, extract, name, predict


def selected(row):
    return (
        row["star"].startswith("K2-")
        and row["n_known"] == "1"
        and all(0.82 < float(p) < 22 for p in row["periods"].split())
    )


def recover(row):
    # Keep only the stellar properties. Do not apply masks, period vetoes or timing priors.
    clean = dict(row, masks="", periods="")
    data = {}
    for c in map(int, row["campaigns"].split()):
        values, sep = extract(clean, c, ignore_masks=True)
        if values is not None:
            data[c] = values
    if len(data) < 2:
        return []
    predictions, _ = predict(clean, data)
    return predictions


def compare(row, pred):
    dips = [v for v in pred if int(v["sign"]) == 1]
    periods = np.array(list(map(float, row["periods"].split())))
    masks = [tuple(map(float, m.split(","))) for m in row["masks"].split("|")]
    details = []
    for v in dips:
        p, e, w = [float(v[k]) for k in ("period", "epoch", "width")]
        # Compare at first and last predicted midpoints over the K2 observing baseline.
        a, b = e, e + np.floor(float(v["baseline"]) / p) * p

        def distance(old):
            per, ref, dur = old
            diff = (a - ref + per / 2) % per - per / 2
            end = diff + (b - a) / p * (p - per)
            return max(abs(diff), abs(end)) / ((w + dur / 24) / 2)

        details.append((min(abs(p / periods - 1)), min(map(distance, masks))))
    if not details:
        return None
    return dict(
        epic=row["epic"],
        tic=row["tic"],
        star=row["star"],
        published_period=np.median(periods),
        period=dips[0]["period"],
        epoch=dips[0]["epoch"],
        width=dips[0]["width"],
        score=dips[0]["k2_score"],
        first_period=int(details[0][0] < 0.001),
        any_period=int(any(a < 0.001 for a, b in details)),
        first_overlap=int(details[0][1] <= 1),
        any_overlap=int(any(b <= 1 for a, b in details)),
        timing_ratio=details[0][1],
    )


def main():
    rows = [r for r in read(base / "twohosts.csv") if selected(r)]
    assert len(rows) == 35
    folder = Path("known_k2")
    folder.mkdir(exist_ok=True)
    summary = []
    for row in rows:
        k = row["epic"]
        if not all(name(k, int(c)).exists() for c in row["campaigns"].split()):
            continue
        f = folder / (k + ".csv")
        if not f.exists():
            pred = recover(row)
            if not pred:
                print("skip", k, flush=True)
                continue
            write(f, pred)
        info = compare(row, read(f))
        if info:
            summary.append(info)
            print(info["star"], info["first_period"], info["first_overlap"], flush=True)
    if summary:
        write("controlsk2.csv", summary)
    print(
        "tested",
        len(summary),
        *(
            sum(v[k] for v in summary)
            for k in ["first_period", "any_period", "first_overlap", "any_overlap"]
        ),
    )


if __name__ == "__main__":
    main()
