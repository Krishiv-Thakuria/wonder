"""Blindly rank both signs, then check old photometry without retuning."""

from cohort import *
import csv
from sweep import binlc


def select(path, rows):
    out = []
    for k in rows:
        fn = path / (k + ".csv")
        if not fn.exists():
            continue
        for row in csv.DictReader(fn.open()):
            v = {a: float(b) for a, b in row.items() if a != "tic"}
            peak, loc, scat = [v[z] for z in ("peak", "local", "scatter")]
            rank = min(peak, loc, scat) - max(0, abs(v["half"]) - 2)
            out.append(dict(tic=k, rank=rank, **v))
    return sorted(out, key=lambda r: -r["rank"])


def test(out, files):
    cache = {}
    for r in out:
        k = r["tic"]
        if k not in cache:
            series = [
                binlc(f)
                for f in files
                if int(f.split("-")[2]) == int(k) and Path(f).exists()
            ]
            cache[k] = np.hstack(series) if series else None
        a = cache[k]
        stats = [0, 0, 0, 0, 0]
        if a is not None:
            stats = evidence(
                a * np.array([1, r["sign"], 1])[:, None],
                r["period"],
                r["epoch"],
                r["width"],
            )
        for name, value in zip(
            ["old_n", "old_pos", "old_mean", "old_local", "old_scatter"], stats
        ):
            r[name] = value
    return out


if __name__ == "__main__":
    keys = [
        s.split()[0]
        for s in Path(sys.argv[1])
        .read_text()
        .splitlines()[int(sys.argv[2]) : int(sys.argv[3])]
    ]
    out = select(Path(sys.argv[4]), keys)
    for sign in (1, -1):
        subset = [r for r in out if r["sign"] == sign]
        print(
            sign,
            len(subset),
            [sum(r["rank"] >= v for r in subset) for v in [4, 5, 6, 7]],
        )
        for r in subset[:6]:
            print(
                r["tic"],
                *[
                    round(r[k], 3)
                    for k in ["period", "rank", "peak", "local", "scatter", "half"]
                ],
            )
    if len(sys.argv) > 5:
        out = test(
            [r for r in out if r["rank"] >= 3],
            Path(sys.argv[5]).read_text().splitlines(),
        )
    write("ranked.csv", out)
