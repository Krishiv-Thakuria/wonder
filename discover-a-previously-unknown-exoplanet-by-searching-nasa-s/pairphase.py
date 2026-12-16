"""Compare one clock with identical binary phases in each available visit."""

from paircheck import np, param, raw, prepare, systems, write, sys


def same(b, tic, sign, rank):
    stars, pred, _ = param(b)
    g = stars[tic]
    r = next(
        r
        for r in pred
        if r["tic"] == tic
        and r["kind"] == "fixed"
        and r["sign"] == str(sign)
        and r["rank"] == str(rank)
    )
    v = next(v for v in systems(b) if v["tic"] == tic)
    p, e, pb = float(r["p"]), float(r["e"]), g["pb"]
    width = p * np.arcsin(g["chord"] / g["ab"] * (p / pb) ** (-2 / 3)) / (2 * np.pi)
    print(p, p / pb, width * 48)
    output = []
    for mode in ["train", "test"]:
        data, _ = prepare(v, g, raw(v, mode))
        rows = []
        for sector, t, y, sd in data:
            for cycle in np.unique(np.rint((t - e) / p).astype(int)):
                center = e + p * cycle
                controls = []
                for k in [0] + [
                    j for j in range(-16, 17) if j != 0 and abs(j * pb) < p * 0.5
                ]:
                    m = abs(t - center - pb * k) < width
                    if m.sum() >= 0.7 * 2 * width * 720:
                        a = -sign * y[m].mean(0)
                        controls.append(
                            dict(
                                mode=mode,
                                sector=sector,
                                cycle=cycle,
                                shift=k,
                                n=int(m.sum()),
                                pdc=a[0],
                                sap=a[1],
                            )
                        )
                if len(controls) < 3 or controls[0]["shift"] != 0:
                    continue
                output.extend(controls)
                z = np.array([[r["pdc"], r["sap"]] for r in controls])
                ranks = (z >= z[0]).sum(0)
                diff = z[0] - np.median(z[1:], axis=0)
                if mode == "test":
                    print(sector, len(z), ranks, np.round(z[0]), np.round(diff))
                rows.append([len(z), *ranks, *z[0], *diff])
        a = np.array(rows)
        print(
            mode,
            len(a),
            np.round(np.median(a, axis=0), 2),
            np.sum(a[:, 1:3] == 1, axis=0),
            np.sum(a[:, -2:] > 0, axis=0),
        )
    write(f"phase{tic}_{sign}_{rank}.csv", output)


if __name__ == "__main__":
    same(int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
