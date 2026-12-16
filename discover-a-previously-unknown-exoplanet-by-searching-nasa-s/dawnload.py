"""Additional Kepler systems with multiple catalog objects and no large timing flags."""

import hashlib
import re
import sys
import time

from beatfetch import cloud_location, get, quarter, unpack
from chainlist import catalog
from sunrise import Path, aux, base, manifests, np, read, requests, write


def plan():
    c = catalog()
    avoid = set(manifests()) | {v["kic"] for v in read(base / "kepleads.csv")}
    selection = []
    for k, objects in c.items():
        if k in avoid or len(objects) < 2:
            continue
        if not all(
            v["status"][:2] == "PP"
            and v["p"] > 1.3
            and v["dur"] > 0
            and 0 < v["depth"] < 12000
            and v["ttv"][1] == "0"
            and v["ttv"][-1] not in "89"
            for v in objects
        ):
            continue
        a = objects[0]
        if not (
            8 < a["kmag"] < 16
            and 0.15 < a["r"] <= 1.3
            and a["rho"] > 0.35
            and a["p"] < 30
        ):
            continue
        priority = 10 ** (0.2 * (13 - a["kmag"])) / a["r"] ** 2
        selection.append(
            {
                "kic": k,
                "n": len(objects),
                "first": a["name"],
                "p": a["p"],
                "r": a["r"],
                "rho": a["rho"],
                "mag": a["kmag"],
                "priority": priority,
            }
        )
    selection.sort(key=lambda a: (-a["priority"], a["kic"]))
    for i, v in enumerate(selection):
        v["group"] = 1 + i // 64
    masks = [v for r in selection for v in c[r["kic"]]]
    write("dawnplan.csv", selection)
    write("dawnmasks.csv", masks)
    print(len(selection), len(masks), "objects in plan", flush=True)


def source(stem):
    f = Path(stem)
    return read(f if f.exists() else base / f)


def list_files(k, s):
    path = Path("dawnindex") / (k + ".txt")
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        page = get(s, cloud_location(k)[1]).decode()
        names = sorted(
            set(re.findall("kplr" + k.zfill(9) + r"-(\d{13})_llc[.]fits", page))
        )
        assert names and set(names) <= set(quarter), (k, names)
        assert len({quarter[v] for v in names}) == len(names)
        path.write_text("\n".join(names) + "\n")
    return [
        {
            "kic": k,
            "q": quarter[v],
            "name": "kplr" + k.zfill(9) + "-" + v + "_llc.fits",
            "sample": "check" if i % 3 == 1 else "train",
        }
        for i, v in enumerate(path.read_text().split())
    ]


def retrieve(v, s):
    k = v["kic"]
    q = int(v["q"])
    path = aux(k, q)
    if not path.exists():
        path.parent.mkdir(exist_ok=True)
        data = get(s, cloud_location(k)[0] + v["name"])
        sha = hashlib.sha256(data).hexdigest()
        t, y = unpack(data, k, q)
        # Keep the hash and empty arrays for entirely flagged quarters.
        # They contribute zero samples and retain their preassigned split.
        assert y.shape == (2, len(t))
        tmp = path.with_suffix(".new.npz")
        np.savez_compressed(tmp, t=t, y=y, sha=sha)
        tmp.replace(path)
    with np.load(path) as h:
        return dict(**v, n=len(h["t"]), sha=str(h["sha"]))


def download(group, mode):
    assert mode in ("train", "check")
    targets = [v for v in source("dawnplan.csv") if int(v["group"]) == group]
    assert targets
    stem = f"dawn{group:02}_"
    if mode == "check":
        assert source(stem + "pred.csv")
    records = []
    index = []
    failures = []
    with requests.Session() as s:
        streak = 0
        for i, v in enumerate(targets):
            k = v["kic"]
            start = time.monotonic()
            try:
                files = list_files(k, s)
                index.extend(files)
                if len(files) >= 9:
                    for r in files:
                        if r["sample"] == mode:
                            records.append(retrieve(r, s))
                streak = 0
                print(
                    i,
                    k,
                    len(files),
                    len(records),
                    round(time.monotonic() - start, 1),
                    flush=True,
                )
            except (
                requests.RequestException,
                AssertionError,
                OSError,
                ValueError,
            ) as ex:
                print("retry", k, str(ex)[:95], flush=True)
                failures.append(k)
                streak += 1
                if streak >= 4:
                    raise
                time.sleep(15)
            if index:
                write(stem + "index.csv", index)
            if records:
                write(stem + mode + ".csv", records)
    if failures:
        raise RuntimeError("incomplete " + str(failures))
    print("complete", group, mode, len(targets), len(index), len(records), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "plan":
        plan()
    else:
        download(int(sys.argv[1]), sys.argv[2])
