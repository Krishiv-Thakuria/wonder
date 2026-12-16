"""Small-planet Kepler singles. Reserve two disjoint sets of quarters."""

from dawnload import (
    source,
    write,
    manifests,
    catalog,
    list_files,
    retrieve,
    requests,
    time,
    sys,
)


def select():
    old = set(manifests()) | {
        v["kic"]
        for name in ["kepleads", "dawnplan", "turnfields"]
        for v in source(name + ".csv")
    }
    targets = []
    for k, rows in catalog().items():
        if k in old or len(rows) != 1:
            continue
        a = rows[0]
        if (
            a["status"][:2] != "PP"
            or a["dur"] <= 0
            or a["ttv"][1] != "0"
            or a["ttv"][-1] in "89"
        ):
            continue
        if not (
            0.18 < a["r"] < 1.2
            and 8 < a["kmag"] <= 16
            and 5 < a["p"] <= 100
            and 0 < a["depth"] < 2200
            and a["rho"] > 0.5
        ):
            continue
        size = a["r"] * 109 * (a["depth"] / 1.0e6) ** 0.5
        if size >= 4:
            continue
        priority = 10 ** (0.2 * (13 - a["kmag"])) / a["r"] ** 2
        targets.append(dict(**a, approximate=size, priority=priority))
    targets.sort(key=lambda r: (-r["priority"], r["kic"]))
    print(len(targets), "eligible")
    targets = targets[:256]
    for i, v in enumerate(targets):
        v["batch"] = 1 + i // 32
    assert len(targets) == 256
    write("insideplan.csv", targets)


def targetlist(batch):
    return [r for r in source("insideplan.csv") if int(r["batch"]) == batch]


def prefix(batch):
    return f"inside{batch:02}_"


def paths(k, s):
    files = list_files(k, s)
    for j, v in enumerate(files):
        v["sample"] = ["train", "check", "train", "train", "confirm"][j % 5]
    return files


def fetch(batch, phase):
    assert phase in ["train", "check", "confirm"]
    stem = prefix(batch)
    targets = targetlist(batch)
    if phase != "train":
        assert source(stem + "pred.csv")
    if phase == "confirm":
        assert source(stem + "checkscore.csv")
    assert len(targets) == 32
    rows = []
    index = []
    failures = []
    with requests.Session() as session:
        for i, v in enumerate(targets, 1):
            k = v["kic"]
            try:
                slots = paths(k, session)
                index.extend(slots)
                if len(slots) >= 13:
                    for a in slots:
                        if a["sample"] == phase:
                            rows.append(retrieve(a, session))
                print(i, k, len(slots), len(rows), flush=True)
            except (
                requests.RequestException,
                AssertionError,
                OSError,
                ValueError,
            ) as err:
                print("retry", k, str(err)[:120], flush=True)
                failures.append(k)
                if len(failures) >= 4:
                    raise
                time.sleep(20)
            if index:
                write(stem + "index.csv", index)
            if rows:
                write(stem + phase + ".csv", rows)
    if failures:
        raise RuntimeError(failures)
    print("done", batch, phase, len(index), len(rows), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "plan":
        select()
    else:
        fetch(int(sys.argv[1]), sys.argv[2])
