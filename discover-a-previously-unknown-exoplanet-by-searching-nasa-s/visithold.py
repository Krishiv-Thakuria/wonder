"""Check signed CHEOPS schedules in independent spacecraft measurements."""

from trojantest import read, write, segments, tess, metrics, base, N, hashlib, np, sys


def run():
    if len(sys.argv) > 1:
        assert sys.argv[1:] == ["332064670"]
        stem = "_332064670"
        digest = "4a4e36bc32a9dfc345a23c508514d434b0d5d39ca1cac92fcc2b693f435904d4"
    else:
        stem = ""
        digest = (base / "visitsha.txt").read_text().strip()
    f = base / ("visitpred" + stem + ".csv")
    assert hashlib.sha256(f.read_bytes()).hexdigest() == digest
    rows = read(f)
    if not stem:
        assert [r for r in rows if r["tic"] == "332064670"] == read(
            base / "visitpred_332064670.csv"
        )
    fields, jobs, _ = segments()
    out = []
    samples = []
    peak = np.full(N, -np.inf)
    for r in rows:
        k = r["tic"]
        a = tess(dict(r, id=k + "_" + r["sign"] + "_" + r["rank"]), fields[k], jobs[k])
        z, sim = metrics(a, int(r["sign"]))
        peak = np.maximum(peak, sim)
        out.append(dict(**r, **{"ts_" + key: v for key, v in z.items()}))
        samples += [
            dict(
                tic=k,
                sign=r["sign"],
                rank=r["rank"],
                **{key: u for key, u in x.items() if key not in ("id", "mission")},
            )
            for x in a[0]
        ]
    for v in out:
        v["higher"] = int(sum(peak >= v["ts_weak"]))
        v["basic"] = int(
            v["ts_files"] >= 2
            and v["ts_positive"] >= 3
            and v["ts_weak"] >= 3.5
            and v["ts_omit"] >= 2
        )
        v["passed"] = int(not stem and v["basic"] and v["higher"] <= 408)
    for r in sorted(out, key=lambda z: -float(z["ts_weak"]))[:10]:
        print(
            r["tic"],
            r["sign"],
            r["rank"],
            round(float(r["period"]), 5),
            r["ts_n"],
            r["ts_positive"],
            round(float(r["ts_weak"]), 3),
            r["higher"],
        )
    write("visittest" + stem + ".csv", out)
    write("visitwindows" + stem + ".csv", samples)
    write(
        "visitmax" + stem + ".csv",
        [dict(rep=i + 1, maximum=z) for i, z in enumerate(peak)],
    )
    print(
        "trials",
        len(out),
        "windows",
        len(samples),
        "basic",
        sum(r["basic"] for r in out),
        "pass",
        sum(r["passed"] for r in out),
    )


if __name__ == "__main__":
    run()
