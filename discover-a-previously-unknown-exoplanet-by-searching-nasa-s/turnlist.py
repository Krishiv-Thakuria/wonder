"""Timing-flagged Kepler multis outside the earlier searches."""

from dawnload import (
    catalog,
    manifests,
    source,
    write,
    list_files,
    retrieve,
    requests,
    sys,
    time,
)


def plan():
    avoid = set(manifests()) | {
        t["kic"] for name in ["kepleads.csv", "dawnplan.csv"] for t in source(name)
    }
    a = catalog()
    entries = []
    for k, v in a.items():
        if k in avoid or len(v) < 2:
            continue
        if not all(
            t["status"][:2] == "PP"
            and t["p"] > 1.3
            and t["dur"] > 0
            and 0 < t["depth"] < 12000
            for t in v
        ):
            continue
        if not (
            8 < v[0]["kmag"] < 16
            and 0.15 < v[0]["r"] <= 1.5
            and v[0]["rho"] > 0.35
            and v[0]["p"] < 30
        ):
            continue
        if not any(t["ttv"][1] != "0" or t["ttv"][-1] in "89" for t in v):
            continue
        j = v[0]
        entries.append(
            dict(
                kic=k,
                first=j["name"],
                n=len(v),
                rho=j["rho"],
                r=j["r"],
                kmag=j["kmag"],
                priority=10 ** (0.2 * (13 - j["kmag"])) / j["r"] ** 2,
            )
        )
    entries.sort(key=lambda t: (-t["priority"], t["kic"]))
    write("turnfields.csv", entries)
    write("turnmask.csv", [r for v in entries for r in a[v["kic"]]])
    print(len(entries), sum(r["n"] for r in entries))


def fetch(mode):
    assert mode in ["train", "check"]
    if mode == "check":
        assert source("turnpred.csv")
    data = []
    index = []
    failures = []
    with requests.Session() as s:
        for j, r in enumerate(source("turnfields.csv")):
            k = r["kic"]
            try:
                group = list_files(k, s)
                index.extend(group)
                if len(group) >= 12:
                    for v in group:
                        if v["sample"] == mode:
                            data.append(retrieve(v, s))
                print(j + 1, k, len(group), len(data), flush=True)
            except (
                requests.RequestException,
                AssertionError,
                OSError,
                ValueError,
            ) as err:
                failures.append(k)
                print("retry", k, str(err)[:140], flush=True)
                if len(failures) >= 4:
                    raise
                time.sleep(15)
            if index:
                write("turnindex.csv", index)
            if data:
                write("turn" + mode + ".csv", data)
    if failures:
        raise RuntimeError(str(failures))
    print("done", mode, len(index), len(data), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "plan":
        plan()
    else:
        fetch(sys.argv[1])
