"""Assess precision near the one overlapping ZTF night for CM Dra."""

from cmground import source, write, pb, np, csv


def run():
    table = [
        r
        for r in source("cmground.csv")
        if r["instrument"] == "ZTF g" and r["eclipse"] == "0"
    ]
    raw = {
        (r["oid"], r["expid"]): float(r["mag"])
        for r in csv.DictReader(open("ztf_g.csv"))
    }
    t = np.array([float(v["btjd"]) for v in table])
    m = np.array([raw[(v["source"], v["exposure"])] for v in table])
    hit = np.array([float(r["original"]) > 1 for r in table])
    oid = np.array([r["source"] for r in table])
    assert hit.sum() == 4 and np.ptp(t[hit]) < 0.05
    ref = t[hit].mean()
    common = oid == oid[hit][0]
    same = (abs(t - ref) < 0.35) & common
    print("Same night", sum(same), "in window", sum(hit))
    off = common & ~same
    near = abs((t - ref + pb / 2) % pb - pb / 2)
    phase = off & (near < 0.05)
    pred = 1000 * np.mean(
        [
            -2.5 * np.log10(1 - float(v["original"]) * 1e-6)
            for v in table
            if float(v["original"]) > 1
        ]
    )
    err = (
        1000
        * np.sqrt(sum(float(v["err"]) ** 2 for v in table if float(v["original"]) > 1))
        / 4
    )
    print("Expected and reported error in mmag", round(pred, 3), round(err, 3))
    out = []
    for sample, idx in [
        ("all", off),
        ("nearby_dates", off & (abs(t - ref) <= 45)),
        ("similar_phase", phase),
        ("both", phase & (abs(t - ref) <= 45)),
    ]:
        if idx.sum() < 2:
            continue
        diff = 1000 * (np.mean(m[hit]) - np.median(m[idx]))
        spread = 1482.6 * np.median(abs(m[idx] - np.median(m[idx])))
        print(sample, sum(idx), round(diff, 2), round(spread, 2))
        out.append(
            dict(
                sample=sample,
                n=sum(idx),
                pred=pred,
                formal=err,
                observed=diff,
                spread=spread,
            )
        )
    write("cmzcheck.csv", out)
    write(
        "cmzg.csv",
        [
            dict(expid=v["exposure"], btjd=z, mag=q, phase_offset=h, hit=int(g))
            for v, z, q, h, g, k in zip(table, t, m, near, hit, common)
            if k
        ],
    )


if __name__ == "__main__":
    run()
