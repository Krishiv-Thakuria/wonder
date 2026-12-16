"""Search outside the known short-period object, with a prior from its transit chord."""

from insideplan import (
    source,
    write,
    manifests,
    catalog,
    requests,
    retrieve,
    time,
    sys,
    paths,
)
from dawnload import np, Path


def axis(p, rho):
    return (6.67430e-11 * 1000 * rho * (86400 * p) ** 2 / (3 * np.pi)) ** (1 / 3)


def geometry(a):
    # Infer the offset from the center for a circular orbit, explicitly allowing
    # measurement errors that push a central passage to slightly longer durations.
    per, hours, rho, dep = [float(a[x]) for x in ("p", "dur", "rho", "depth")]
    x = axis(per, rho)
    k = np.sqrt(dep * 1.0e-6)
    cen = np.arcsin((1 + k) / x) * per * 24 / np.pi
    chord = hours / cen
    u = np.sin(hours * np.pi / (24 * per)) ** 2
    impact = np.sqrt(max(0, ((1 + k) ** 2 - x * x * u) / (1 - u)))
    return dict(a_star=x, center=cen, ratio=chord, b=impact)


def select():
    used = set(manifests()) | {
        r["kic"]
        for f in ["kepleads", "dawnplan", "turnfields", "insideplan"]
        for r in source(f + ".csv")
    }
    found = []
    for k, rows in catalog().items():
        if k in used or len(rows) != 1:
            continue
        r = rows[0]
        if r["status"][:2] != "PP" or r["ttv"][1] != "0" or r["ttv"][-1] in "89":
            continue
        if not (
            0.46 < r["p"] <= 5
            and 0.16 < r["r"] <= 1.45
            and 8 < r["kmag"] <= 16
            and 0 < r["dur"] < 15
            and 0.4 < r["rho"]
            and 0 < r["depth"] < 2800
        ):
            continue
        g = geometry(r)
        if not (0.85 < g["ratio"] < 1.13):
            continue
        # Priority approximately scales with the expected event S/N at twice the known period.
        priority = (
            10 ** (0.2 * (13 - r["kmag"]))
            / r["r"] ** 2
            / (r["p"] ** (1 / 3) * r["rho"] ** (1 / 6))
        )
        found.append(dict(**r, **g, priority=priority))
    print(len(found), "eligible")
    chosen = sorted(found, key=lambda r: (-r["priority"], r["kic"]))[:128]
    assert len(chosen) == 128
    for i, r in enumerate(chosen):
        r["batch"] = i // 32 + 1
    write("rimhosts.csv", chosen)
    for k in ["kmag", "p", "b", "r", "rho"]:
        print(k, np.percentile([r[k] for r in chosen], [0, 50, 100]))


def prefix(b):
    return f"rim{b:02d}_"


def targets(b):
    v = [r for r in source("rimhosts.csv") if int(r["batch"]) == b]
    assert len(v) == 32
    return v


def fetch(b, mode):
    assert mode in ["train", "test"]
    name = prefix(b)
    if mode == "test":
        assert source(name + "pred.csv")
    index = []
    rows = []
    failed = []
    with requests.Session() as client:
        for i, r in enumerate(targets(b), 1):
            k = r["kic"]
            try:
                dates = paths(k, client)
                index.extend(dates)
                if len(dates) >= 13:
                    for v in dates:
                        if (v["sample"] == "train") == (mode == "train"):
                            rows.append(retrieve(v, client))
                print(i, k, len(dates), len(rows), flush=True)
            except (
                requests.RequestException,
                AssertionError,
                OSError,
                ValueError,
            ) as err:
                print("retry", k, str(err)[:120], flush=True)
                failed.append(k)
                if len(failed) >= 4:
                    raise
                time.sleep(20)
            if index and mode == "train":
                write(name + "index.csv", index)
            if rows:
                write(name + mode + ".csv", rows)
    if failed:
        raise RuntimeError(failed)
    if mode == "test":
        assert source(name + "index.csv") == [dict(r, q=str(r["q"])) for r in index]
    print("done", b, mode, len(index), len(rows), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "select":
        select()
    else:
        fetch(int(sys.argv[1]), sys.argv[2])
