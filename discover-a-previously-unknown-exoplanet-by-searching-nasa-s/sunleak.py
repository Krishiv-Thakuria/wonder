"""How much of each strong fixed prediction falls inside moving known transits?"""

from suncheck import box, parts, summarize
from sunrise import base, manifests, np, read, rows_for, series, stars, write
from suntiming import augmented


def compare():
    table = read(base / "sunhold.csv")
    out = []
    for r in table:
        if int(r["sign"]) != 1 or float(r["stat"]) < 4:
            continue
        k = r["kic"]
        m = stars()[k]
        w = augmented(k, m)
        assert len(w) > len(m) and r["method"] == "0"
        files = manifests()[k]
        for mode in ["train", "check"]:
            primary = series(rows_for(k, files, mode), m)
            extra = series(rows_for(k, files, mode), w)
            before = summarize(parts(primary, r)[0])
            after = summarize(parts(extra, r)[0])
            assert (
                abs(
                    before["stat"] - float(r["training" if mode == "train" else "stat"])
                )
                < 1e-8
            )
            # Count admitted near-center samples and partition their contribution.
            p, e, d = [float(r[a]) for a in ("p", "e", "width")]
            t = np.concatenate([v[1] for v in primary])
            f = np.concatenate([v[2][:, 0] for v in primary])
            active = box(t - e, p, d)
            keep = active > 0.5
            inside = np.zeros(len(t), bool)
            for target in w[len(m) :]:
                q, b, h = [float(target[a]) for a in ["p", "t", "dur"]]
                inside |= (
                    abs((t - b + q / 2) % q - q / 2) < 1.1 * h / 24 + 29.4244 / 1440
                )
            counts = []
            for attribute in [inside, ~inside]:
                mask = attribute & keep
                counts.extend([int(mask.sum()), float(-f[mask].mean())])
            out.append(
                {
                    "kic": k,
                    "sample": mode,
                    "p": r["p"],
                    "original": before["stat"],
                    "wide": after["stat"],
                    "ppm_orig": before["depth"],
                    "ppm_wide": after["depth"],
                    "near": counts[0],
                    "near_ppm": counts[1],
                    "far": counts[2],
                    "far_ppm": counts[3],
                }
            )
            print(
                k,
                mode,
                np.round(
                    [
                        before["stat"],
                        after["stat"],
                        before["depth"],
                        after["depth"],
                        *counts,
                    ],
                    2,
                ),
            )
    write("sunleak.csv", out)


if __name__ == "__main__":
    compare()
