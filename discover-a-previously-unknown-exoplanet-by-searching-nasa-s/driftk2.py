"""A supplemental search subtracting the response at neighboring pointing cycles."""

from k2search import (
    predict,
    read,
    base,
    write,
    Path,
    np,
    extract,
    name,
    tick,
    standardize,
)
from blindk2 import selected, compare
import sys

roll = 12 * 0.020433603


def remove_repeat(blocks):
    # The same predicted pointing phase on either side, excluding the central step.
    for b in blocks:
        z = b["z"]
        n = z.shape[1]
        delta = np.arange(-10, 11)
        offsets = delta[delta != 0] * roll / tick
        at = np.arange(n)[:, None] + offsets
        i = np.floor(at).astype(int).clip(0, n - 2)
        f = (at - i)[:, :, None]
        transformed = np.zeros_like(z)
        for w, row in enumerate(z):
            good = np.any(row != 0, axis=1)
            use = good[i] & good[i + 1] & (at >= 0) & (at < n - 1)
            fraction = use.sum(1)
            shifted = row[i] * (1 - f) + row[i + 1] * f
            # Suppress persistent structure using only nonzero time offsets.
            eligible = good & (fraction >= 6)
            if eligible.sum() < 150:
                continue
            baseline = np.zeros_like(row)
            baseline[eligible] = np.nanmedian(
                np.where(use[eligible, :, None], shifted[eligible], np.nan), axis=1
            )
            transformed[w] = standardize(row - baseline, eligible)
        b["z"] = transformed
        b["combo"] = transformed.mean(axis=-1)


def run(row, control):
    data = {}
    for c in map(int, row["campaigns"].split()):
        values, _ = extract(row, c, ignore_masks=control)
        if values is not None:
            data[c] = values
    if len(data) < 2:
        return []
    clean = dict(row, masks="", periods="") if control else row
    pred, _ = predict(clean, data, transform=remove_repeat)
    return pred


def main():
    control = "--known" in sys.argv
    folder = Path("driftcontrol" if control else "drift")
    folder.mkdir(exist_ok=True)
    full = [r for r in read(base / "twohosts.csv") if not control or selected(r)]
    out = []
    for row in full:
        k = row["epic"]
        if not all(name(k, int(c)).exists() for c in row["campaigns"].split()):
            continue
        f = folder / (k + ".csv")
        if not f.exists():
            pred = run(row, control)
            if not pred:
                print("skip", k, flush=True)
                continue
            write(f, pred)
            print(
                row["star"],
                "top",
                [round(float(v["k2_score"]), 2) for v in pred if int(v["rank"]) == 1],
                flush=True,
            )
        pred = read(f)
        if control:
            diag = compare(row, pred)
            if diag:
                out.append(diag)
        else:
            out.extend(pred)
    if not out:
        return
    write("driftcontrol.csv" if control else "driftforecast.csv", out)
    if control:
        print(
            "controls",
            len(out),
            *(
                sum(v[k] for v in out)
                for k in ["first_period", "any_period", "first_overlap", "any_overlap"]
            ),
        )
    else:
        print("forecasts", len(out), len({r["epic"] for r in out}))


if __name__ == "__main__":
    main()
