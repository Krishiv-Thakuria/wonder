"""Pick small stars using catalog properties alone. Collect only the chosen era."""

from latepool import read, write, sys, np, Path, time, requests
from compact109 import collect, cache
import json


def select():
    pool = read("latepool.csv")
    stars = {}
    rows = []
    if Path("lateparams.json").exists() and not Path("properties0.json").exists():
        stars = json.loads(Path("lateparams.json").read_text())
    for j in range(0, len(pool) if not stars else 0, 380):
        f = Path(f"properties{j}.json")
        for v in json.loads(f.read_bytes())["data"]:
            k = str(v["ID"])
            stars[k] = {
                key: v.get(key)
                for key in "ID ra dec Tmag Teff rad mass GAIA contratio logg disposition objType splists".split()
            }
    Path("lateparams.json").write_text(
        json.dumps(stars, separators=(",", ":"), sort_keys=True)
    )
    for x in pool:
        k = x["tic"]
        if k not in stars:
            continue
        z = stars[k]
        if z.get("disposition") or z.get("objType") != "STAR":
            continue
        if not (
            0.045 <= (z.get("rad") or 0) <= 0.72
            and 0.055 <= (z.get("mass") or 0) <= 1.6
            and (z.get("Teff") or 0) > 1800
        ):
            continue
        if (z.get("contratio") or 0) > 0.8:
            continue
        sample = (
            "cool" if z["Teff"] < 4900 else ("hot" if z["Teff"] >= 11000 else "middle")
        )
        d = 1e6 * (0.009158 / z["rad"]) ** 2
        priority = d * np.sqrt(len(x["search"].split())) / float(x["one"])
        rows.append(
            dict(
                **x,
                sample=sample,
                ra=z["ra"],
                dec=z["dec"],
                gaia=z["GAIA"],
                T=z["Tmag"],
                K=z["Teff"],
                radius=z["rad"],
                mass=z["mass"],
                logg=z["logg"],
                contamination=z["contratio"],
                lists=z.get("splists"),
                earth_ppm=d,
                priority=priority,
            )
        )
    rows.sort(key=lambda r: -r["priority"])
    for sample in ["cool", "hot", "middle"]:
        a = [r for r in rows if r["sample"] == sample]
        print(
            sample,
            len(a),
            "recent",
            sum(len(r["search"].split()) for r in a),
            "early",
            sum(len(r["hold"].split()) for r in a),
        )
    write("latestars.csv", rows)


def get(tag, count=None):
    assert tag in ("search", "hold")
    cache.mkdir(exist_ok=True)
    stars = read("latestars.csv")[:count]
    out = []
    fail = 0
    for i, v in enumerate(stars):
        for name in v[tag].split():
            try:
                sha, n = collect(name)
                fail = 0
            except (
                requests.RequestException,
                OSError,
                AssertionError,
                ValueError,
            ) as e:
                print("Retry needed", name, str(e)[:85], flush=True)
                sha, n = "failed", 0
                time.sleep(12)
                fail += 1
            out.append(dict(tic=v["tic"], file=name, sha256=sha, n=n))
            if fail >= 6:
                raise RuntimeError("Pause after repeated data access failures")
        if i % 5 == 0 or i == len(stars) - 1:
            print(tag, i + 1, len(out), sum(w["n"] for w in out), flush=True)
            write(
                "latefiles_" + tag + (str(count) if count is not None else "") + ".csv",
                out,
            )


if __name__ == "__main__":
    if len(sys.argv) == 1:
        select()
    else:
        get(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else None)
