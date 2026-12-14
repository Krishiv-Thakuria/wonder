import csv, glob, collections


def rows(f):
    return csv.DictReader(l for l in open(f) if not l.startswith("#"))


known = {r["TIC ID"] for f in ["toi.csv", "ctoi.csv"] for r in rows(f)} | {
    r["tic_id"][4:] for r in rows("ps.csv")
}
stars = collections.defaultdict(list)
num = 0
for f in sorted(glob.glob("tce*.csv")):
    for r in rows(f):
        k = r["ticid"]
        num += 1
        if k in known:
            continue

        def val(s):
            try:
                return float(r["tce_" + s])
            except:
                return -1

        p, d, s, n, a, t, b, o, x, y, z = map(
            val,
            "period depth model_snr num_transits prad duration impact bin_oedp_stat ditco_msky ditco_msky_err ws_maxmes".split(),
        )
        if (
            0.55 < p < 12
            and 80 < d < 6000
            and s > 7
            and n >= 3
            and 0 < a < 12
            and 0.5 < t < min(6, 3 * p)
            and b < 0.92
            and abs(o) < 3
            and (x < 4 or x < 2 * y)
            and z < 0.7 * s
        ):
            stars[k].append((s, r))
cands = sorted(
    stars, key=lambda k: (len(stars[k]), max(s for s, r in stars[k])), reverse=True
)
if __name__ == "__main__":
    print(num, len(stars))
    for k in cands[:21]:
        print(
            k,
            [
                (
                    r["sectors"],
                    *[
                        round(float(r["tce_" + n]), 3)
                        for n in "period model_snr depth prad duration impact ditco_msky".split()
                    ],
                )
                for s, r in stars[k]
            ][:3],
        )
    with open("selected.csv", "w") as f:
        keys = [
            "ticid",
            "sectors",
            "tce_period",
            "tce_time0bt",
            "tce_duration",
            "tce_model_snr",
            "tceid",
        ]
        w = csv.DictWriter(
            f, fieldnames=keys, extrasaction="ignore", lineterminator="\n"
        )
        w.writeheader()
        for k in cands[:25]:
            w.writerow(max(stars[k], key=lambda z: z[0])[1])
