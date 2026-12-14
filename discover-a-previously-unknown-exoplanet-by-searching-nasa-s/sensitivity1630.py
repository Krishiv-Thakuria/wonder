"""Test recovery of simulated loss in the observed halo, including profile mismatches."""

from palomar1630 import phot, positions, csv, np, write


def selected():
    rows = [
        r
        for r in csv.DictReader(open("ground1630.csv"))
        if float(r["inner"]) == 5.5
        and float(r["beta"]) == 3.0
        and r["filtercode"] in ("zr", "zi")
    ]
    pairs = list(zip(rows[::2], rows[1::2]))
    assert all(r["pair"] == c["pair"] for r, c in pairs)
    return pairs


def rate(a):
    y = np.array(
        [
            [
                float(r["flux0"]),
                float(c["flux0"]),
                float(r["sigma"]) ** 2 + float(c["sigma"]) ** 2,
            ]
            for r, c in a
        ]
    )
    return 1 - np.sum(y[:, 0] / y[:, 2]) / np.sum(y[:, 1] / y[:, 2])


def add(r, c, beta, scale, offset, depth):
    flux = depth * float(c["flux0"])

    def sim(y, h, x, z):
        width = float(r["seeing"]) * scale / 1.012
        alpha = width / (2 * np.sqrt(2 ** (1 / beta) - 1))
        psf = (
            (beta - 1)
            / (np.pi * alpha**2)
            * (1 + ((x - offset) ** 2 + (z - offset) ** 2) / alpha**2) ** (-beta)
        )
        return y - flux * psf / 10 ** (0.4 * (20 - h["MAGZP"]))

    return phot(
        {k: r[k] for k in ("bjd", "filefracday", "seeing")},
        5.5,
        3.0,
        positions,
        15.5,
        sim,
    )


def main():
    pairs = selected()
    baseline = rate(pairs)
    print("baseline", baseline)
    loo = [rate(pairs[:i] + pairs[i + 1 :]) for i in range(len(pairs))]
    print("omission", min(loo), max(loo))
    out = []
    for depth in [0.045, 0.060]:
        for beta, width, off in [
            (3.0, 1.0, 0.0),
            (2.25, 1.0, 0.2),
            (4.0, 1.0, -0.2),
            (3.0, 0.85, 0.2),
            (3.0, 1.15, -0.2),
        ]:
            injected = [(add(r, c, beta, width, off, depth), c) for r, c in pairs]
            fitted = rate(injected)
            out.append(
                dict(
                    depth=depth,
                    beta=beta,
                    width=width,
                    offset_xy_px=off,
                    original=baseline,
                    after=fitted,
                    additional=fitted - baseline,
                    min_omit=min(loo),
                    max_omit=max(loo),
                )
            )
            print(
                depth,
                beta,
                width,
                off,
                round(fitted, 4),
                round(fitted - baseline, 4),
                flush=True,
            )
    write("sensitivity1630.csv", out)


if __name__ == "__main__":
    main()
