"""Can TESS recover a box at the 55 Cnc forecast phase? Include known planet for scale."""

from trojantest import read, write, segments, tess, np, metrics, base


def run():
    k = "332064670"
    rows = read(base / "visitpred_332064670.csv")
    r = dict(rows[0], id="55")
    assert r["rank"] == r["sign"] == "1" and r["tic"] == k
    fields, jobs, _ = segments()
    m = fields[k]
    a = next(v for v in m if v["pl_name"] == "55 Cnc e")
    planet = dict(
        r,
        period=a["pl_orbper"],
        epoch=float(a["pl_tranmid"]) - 2457000,
        width=float(a["pl_trandur"]) * 0.7 / 24,
    )
    known = tess(planet, m, jobs[k], ignore=a["pl_name"])
    roll = [
        float(v["roll"])
        for v in read(base / "visitevents_332064670.csv")
        if v["rank"] == v["sign"] == "1"
    ]
    print("CHEOPS median depth", np.median(roll))
    results = []
    for label, ppm in [
        ("reference", 0),
        ("prediction", 0),
        ("prediction", 50),
        ("prediction", 100),
        ("prediction", 200),
        ("prediction", 400),
    ]:
        data = known if label == "reference" else tess(r, m, jobs[k], delta=ppm)
        z, _ = metrics(data, 1)
        d = np.array([[v["depth1"], v["depth2"]] for v in data[0]])
        mean = d.mean(0)
        err = d.std(0, ddof=1) / len(d) ** 0.5
        results.append(
            dict(
                case=label,
                add_ppm=ppm,
                corr=mean[0],
                corr_se=err[0],
                raw=mean[1],
                raw_se=err[1],
                **z,
            )
        )
        print(
            label,
            ppm,
            z["n"],
            z["positive"],
            np.round(mean, 1),
            np.round(err, 1),
            round(float(z["weak"]), 2),
            round(float(z["omit"]), 2),
        )
    write("check55.csv", results)


if __name__ == "__main__":
    run()
