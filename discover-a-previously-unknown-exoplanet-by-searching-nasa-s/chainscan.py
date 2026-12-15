"""Run both period ranges for every preselected orbital gap. Lock the best clock per sign."""

from chainflux import profile, stats, read, np
from chainfetch import path, verify, Path, hashlib
from beatsweep import scan_one
from beatlist import write
from collections import defaultdict
import gzip


def ranges():
    by = defaultdict(list)
    for i, v in enumerate(read("chainpred.csv"), 1):
        p = float(v["pred"])
        for name, scale in [("narrow", 0.001), ("wide", 0.01)]:
            by[v["kic"]].append(
                dict(
                    which=name,
                    j=i,
                    side=v["side"],
                    lo=p * (1 - scale),
                    hi=p * (1 + scale),
                )
            )
    assert len(by) == 51 and sum(map(len, by.values())) == 160
    assert max(map(len, by.values())) <= 12
    return by


def scan(k, prof, intervals):
    peaks = scan_one(k, offsets=(0.0,), provided=(prof, 10.0, 0.0), bands=intervals)
    results = []
    events = []
    for peak in peaks:
        j = peak["band"]
        b = intervals[j]
        pred = dict(
            kic=k,
            slot=b["j"],
            band=b["which"],
            sign=peak["sign"],
            period=peak["period"],
            epoch=peak["epoch"],
            width=peak["width"],
            mode=0.0,
        )
        values, ev = stats(prof, pred)
        assert b["lo"] - 1e-10 <= pred["period"] <= b["hi"] + 1e-10
        assert values["n"] == peak["n"] and np.isclose(values["score"], peak["score"])
        results.append(dict(**pred, **values))
        events += ev
    return results, events


def savegzip(name, ev):
    write(name, ev)
    p = Path(name)
    Path(name + ".gz").write_bytes(gzip.compress(p.read_bytes(), mtime=0))


def run():
    files = verify("train")
    windows = []
    clocks = []
    for k, bands in ranges().items():
        assert not any(path(k, q).exists() for q in range(1, 18, 3))
        assert all(path(a, q).exists() for a, q in files if a == k)
        prof = profile(k, "train")
        a, z = scan(k, prof, bands)
        print(
            k,
            len(a),
            len(z),
            round(max([x["score"] for x in a], default=0.0), 2),
            flush=True,
        )
        windows += z
        clocks += a
    write("chainclocks.csv", clocks)
    savegzip("chainwindows.csv", windows)
    digest = hashlib.sha256(Path("chainclocks.csv").read_bytes()).hexdigest()
    Path("chainsha.txt").write_text(digest + "\n")
    print(len(clocks), "fits", len(windows), "windows", digest)


if __name__ == "__main__":
    run()
