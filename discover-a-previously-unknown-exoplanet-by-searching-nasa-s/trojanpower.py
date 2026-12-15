"""Check the two timing tests with injections and recover known TESS transits."""

from trojantest import read, base, segments, cheops, tess, np, metrics, decision, write


def known():
    fields, jobs, _ = segments()
    rows = []
    for r in read(base / "trojanplan.csv"):
        k = r["tic"]
        if any(v["planet"] == r["planet"] for v in rows):
            continue
        h = next(v for v in fields[k] if v["pl_name"] == r["planet"])
        test = dict(r, epoch=float(h["pl_tranmid"]) - 2457000)
        sample = tess(test, fields[k], jobs[k], ignore=r["planet"])
        z, _ = metrics(sample, 1)
        depth = np.median([v["depth1"] for v in sample[0]]) if sample[0] else None
        rows.append(
            dict(planet=r["planet"], tic=k, depth=depth, catalog=h["pl_trandep"], **z)
        )
    write("trojanknown.csv", rows)
    print(
        "TESS anchors",
        len(rows),
        "score at least 3.5",
        sum(v["weak"] >= 3.5 for v in rows),
        flush=True,
    )


def inject():
    fields, jobs, slots = segments()
    reference = {r["id"]: r for r in read("trojantest.csv") if r["sign"] == "1"}
    peaks = sorted([float(v["maximum"]) for v in read("trojanmax.csv")], reverse=True)
    out = []
    for r in read(base / "trojanplan.csv"):
        k = r["tic"]
        original = reference[r["id"]]
        if (
            min(int(original[k]) for k in ["ch_n", "ts_n"]) < 3
            or int(original["ts_files"]) < 2
        ):
            continue
        for ppm in [200, 500, 1500]:
            a = cheops(r, fields[k], slots[r["id"]], delta=ppm)
            b = tess(r, fields[k], jobs[k], delta=ppm)
            ans, _ = decision(r, 1, a, b)
            assert all(ans[f] == int(original[f]) for f in ("ch_n", "ts_n", "ts_files"))
            ok = int(ans["basic"] and ans["joint"] > peaks[408])
            out.append(
                dict(
                    id=r["id"],
                    tic=k,
                    ppm=ppm,
                    ch=ans["ch_weak"],
                    ts=ans["ts_weak"],
                    ch_omit=ans["ch_omit"],
                    ts_omit=ans["ts_omit"],
                    basic=ans["basic"],
                    above=ok,
                )
            )
        print(
            "injected", r["id"], r["planet"], [v["above"] for v in out[-3:]], flush=True
        )
    for ppm in (200, 500, 1500):
        v = [r for r in out if r["ppm"] == ppm]
        print(
            ppm,
            "ppm",
            sum(r["basic"] for r in v),
            sum(r["above"] for r in v),
            "of",
            len(v),
        )
    write("trojaninject.csv", out)


if __name__ == "__main__":
    known()
    inject()
