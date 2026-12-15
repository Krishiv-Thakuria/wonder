"""Compare held Kepler control windows with published linear and measured schedules."""

import sys
from beatlist import read, write, Path
from beatprofile import (
    durations,
    profiles,
    extract,
    centers,
    step,
    start,
    leg,
    path,
    np,
)
from beatverify import actual, archive
from chainlist import catalog
from beatfetch import quarter


def usable(k):
    return all(
        path(k, quarter[t]).exists()
        for t in Path("quarters", k + ".txt").read_text().split()
        if leg(quarter[t]) == "test"
    )


def report(z, q):
    n = len(z)
    score = z.sum(0) / np.sqrt(max(1, n))
    pos = z.min(1) > 0
    omit = (z.sum(0) - z.max(0)).min() / np.sqrt(n - 1) if n > 1 else 0
    return dict(
        n=n,
        nq=len(np.unique(q)),
        positive=int(pos.sum()),
        pdc=score[0],
        sap=score[1],
        weak=score.min(),
        omit=omit,
        basic=int(
            omit >= 2
            and score.min() >= 3.5
            and pos.sum() >= 3
            and len(np.unique(q)) >= 2
        ),
    )


def exact(prof, b, events):
    ix = np.floor((np.array(events) - start) / step + 0.5).astype(int)
    ix = ix[(ix >= 0) & (ix < len(centers))]
    ix = ix[prof[b, ix, 2] > 0]
    return centers[ix], prof[b, ix, 2].astype(int) - 1, prof[b, ix, :2].astype(float)


def compare():
    cat = catalog()
    ctl = [v for v in read("beatstars.csv") if v["hidden"]]
    clocks = {v["kic"]: v for v in read("beatadaptive.csv")}
    linear = {v["kic"]: v for v in read("beatfixed.csv")}
    if "--fetch" in sys.argv:
        archive(ctl)
    obs = actual()
    summary = []
    data = []
    for s in ctl:
        k = s["kic"]
        if "--partial" in sys.argv and not usable(k):
            continue
        assert usable(k)
        prof, cycle, phase = profiles(k, "test")
        a = clocks[k]
        x = next(r for r in cat[k] if float(r["koi"]) == float(s["hidden"][1:]))
        width = float(a["width"])
        b = durations.index(width)
        p = x["p"]
        e = (x["t"] - start) % p + start
        ref = dict(period=p, epoch=e, mode=0, sign=1)
        times = obs[s["hidden"]]
        models = [
            ("training", extract(prof, b, a, cycle, phase)),
            (
                "fixed",
                extract(
                    prof,
                    durations.index(float(linear[k]["width"])),
                    linear[k],
                    cycle,
                    phase,
                ),
            ),
            ("catalog", extract(prof, b, ref, cycle, phase)),
        ]
        if times:
            models.append(("individual", exact(prof, b, times)))
        for name, (t, q, z) in models:
            offset = ((t - x["t"] + p / 2) % p - p / 2) * 1440
            summary.append(
                dict(
                    kic=k,
                    koi=x["koi"],
                    label=x["name"],
                    ref_period=p,
                    ref_t=x["t"],
                    hours=x["dur"],
                    ppm=x["depth"],
                    model=name,
                    width=width if name != "fixed" else linear[k]["width"],
                    offset_min=np.median(abs(offset)) if len(t) else "",
                    **report(z, q),
                )
            )
            for tm, qu, depth, off in zip(t, q, z, offset, strict=True):
                data.append(
                    dict(
                        kic=k,
                        model=name,
                        t=tm,
                        q=qu,
                        offset_min=off,
                        pdc=depth[0],
                        sap=depth[1],
                    )
                )
    write("beatdiagnose.csv", summary)
    write("beatdiagnosewindows.csv", data)


def check():
    if "--partial" not in sys.argv:
        adaptive = read("beatadaptive.csv")
        forecasts = {
            r["kic"]: r for r in read("beatpred.csv") if r["rank"] == r["sign"] == "1"
        }
        assert len(adaptive) == 32
        assert all(
            all(forecasts[r["kic"]][k] == v for k, v in r.items()) for r in adaptive
        )
    a = read("beatdiagnose.csv")
    win = read("beatdiagnosewindows.csv")
    groups = {}
    for v in win:
        assert leg(int(v["q"])) == "test"
        groups.setdefault((v["kic"], v["model"]), []).append(v)
    source = {}
    if Path("beattest.csv").exists():
        source = {
            r["kic"]: r
            for r in read("beattest.csv")
            if r["control"] == "1" and r["rank"] == r["sign"] == "1"
        }
    else:
        for r in Path("evready").glob("*.csv"):
            source[r.stem] = read(r)[0]
    for v in a:
        k = v["kic"]
        rows = groups.get((k, v["model"]), [])
        z = np.array([[float(r["pdc"]), float(r["sap"])] for r in rows]).reshape(-1, 2)
        q = np.array([int(r["q"]) for r in rows])
        for f, x in report(z, q).items():
            assert np.isclose(float(v[f]), x)
        if v["model"] == "training" and k in source:
            assert np.isclose(float(v["weak"]), float(source[k]["weak"]))
    for model in ["training", "fixed", "catalog", "individual"]:
        rows = [r for r in a if r["model"] == model]
        print(
            model,
            len(rows),
            "basic",
            sum(int(v["basic"]) for v in rows),
            "median",
            round(np.median([float(v["weak"]) for v in rows]), 2),
        )
    for v in a:
        if v["model"] == "training" and v["basic"] == "0":
            print(
                v["kic"],
                v["label"],
                v["n"],
                v["positive"],
                round(float(v["offset_min"]), 1),
                [
                    (r["model"], round(float(r["pdc"]), 2), round(float(r["sap"]), 2))
                    for r in a
                    if r["kic"] == v["kic"]
                ],
            )
    for k in sorted({r["kic"] for r in a if r["model"] == "training"}):
        values = {r["model"]: float(r["weak"]) for r in a if r["kic"] == k}
        if abs(values["training"] - values["fixed"]) > 0.001:
            print(
                k, "timing adjustment", round(values["training"] - values["fixed"], 2)
            )


if __name__ == "__main__":
    if "--offline" not in sys.argv:
        compare()
    check()
