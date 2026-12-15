"""Download and scan later TESS data, retaining every ranked clock before K2 access."""

from backward import train, base, Path, read, write, cache
from fineback import center, untrim
from compact109 import sector, collect
from time import monotonic
from collections import Counter
import sys, requests, hashlib, gzip, re


def check():
    a = read(base / "backhosts.csv")
    assert len(a) == len({v["tic"] for v in a}) == len({v["epic"] for v in a}) == 256
    allfiles = {f for r in a for f in r["tess"].split()}
    assert len(allfiles) == sum(len(r["tess"].split()) for r in a) == 917
    for sample in ("twohosts", "sample109"):
        assert not (
            {v["tic"] for v in a} & {v["tic"] for v in read(base / (sample + ".csv"))}
        )
    for r in a:
        times = [sector(f) for f in r["tess"].split()]
        assert (
            len(times) >= 3
            and times == sorted(set(times))
            and times[-1] - times[0] >= 24
        )
        assert all(int(f.split("-")[2]) == int(r["tic"]) for f in r["tess"].split())
        assert len(r["campaigns"].split()) == 1
        assert all(float(k.split(",")[0]) > 0 for k in r["masks"].split("|"))
    print(len(a), len(allfiles), Counter(v["campaigns"] for v in a), flush=True)
    return a


def run_one(row, outdir):
    path = outdir / row["epic"]
    path.mkdir(parents=True, exist_ok=True)
    if (path / "count.txt").exists():
        return
    start = monotonic()
    scores, windows = train(row, False)
    series = untrim(row, False)
    pairs = []
    for q in scores:
        fine = center(series, q)
        pairs.append(
            dict(
                **q,
                fit_period=fine["period"],
                fit_epoch=fine["epoch"],
                fit_depth=fine["depth"],
                fit_score=fine["fit_score"],
                fit_windows=fine["refit_windows"],
                offset_a=fine["start_offset"],
                offset_b=fine["end_offset"],
            )
        )
    if pairs:
        write(path / "pred.csv", pairs)
        write(path / "ev.csv", windows)
    (path / "count.txt").write_text(str(len(pairs)))
    print("scan", row["epic"], len(pairs), round(monotonic() - start, 1), flush=True)


def final(a, outdir):
    done = []
    epochs = []
    counts = []
    for row in a:
        path = outdir / row["epic"]
        if not (path / "count.txt").exists():
            continue
        n = int((path / "count.txt").read_text())
        counts.append(dict(epic=row["epic"], tic=row["tic"], count=n))
        if n:
            v = read(path / "pred.csv")
            assert len(v) == n
            done.extend(v)
            epochs.extend(read(path / "ev.csv"))
    print(
        "computed",
        len(counts),
        "fields",
        len(done),
        "clocks",
        len(epochs),
        "training events",
        flush=True,
    )
    if len(counts) != len(a):
        return
    write("backcounts.csv", counts)
    write("backpred.csv", done)
    write("backwindows.csv", epochs)
    Path("backwindows.csv.gz").write_bytes(
        gzip.compress(Path("backwindows.csv").read_bytes(), mtime=0)
    )
    if not Path("backfiles.csv").exists():
        return
    ids = read("backfiles.csv")
    assert len(ids) == 917 == len({v["sha256"] for v in ids})
    assert all(re.fullmatch("[a-f0-9]{64}", v["sha256"]) for v in ids)
    assert not any(
        (Path("ever") / (r["epic"] + "-" + r["campaigns"] + ".fits")).exists()
        for r in a
    )
    print(hashlib.sha256(Path("backpred.csv").read_bytes()).hexdigest())


def main():
    rows = check()
    if "--check" in sys.argv:
        return
    ledger = []
    cache.mkdir(exist_ok=True)
    outdir = Path("backscan")
    for row in rows:
        files = row["tess"].split()
        if "--fetch" in sys.argv:
            for f in files:
                try:
                    h, n = collect(f)
                except (
                    requests.RequestException,
                    ValueError,
                    AssertionError,
                    OSError,
                ) as ex:
                    print(
                        "retry",
                        row["epic"],
                        f,
                        type(ex).__name__,
                        str(ex)[:100],
                        flush=True,
                    )
                    continue
                ledger.append(
                    dict(
                        epic=row["epic"],
                        tic=row["tic"],
                        sector=sector(f),
                        file=f,
                        sha256=h,
                        cadences=n,
                    )
                )
                print("file", len(ledger), row["epic"], sector(f), n, flush=True)
            if ledger:
                write("backfiles.csv", ledger)
        if "--download-only" in sys.argv:
            continue
        if not all((cache / (f + ".npz")).exists() for f in files):
            continue
        run_one(row, outdir)
    if "--download-only" not in sys.argv:
        final(rows, outdir)


if __name__ == "__main__":
    main()
