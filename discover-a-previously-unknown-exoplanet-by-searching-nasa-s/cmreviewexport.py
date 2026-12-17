"""Export just the fixed templates, observation times and measured aperture flux."""

from cmnoise import (
    np,
    readobs,
    e,
    p,
    curves,
    kernel,
    valid,
    blocks,
    timing,
    write,
    source,
)


def run():
    out = []
    t, y = readobs(26)
    mid = e + p * round((np.median(t) - e) / p)
    x = (t - mid) * 1440
    models = list(curves(26, mid))
    for j, (lo, hi) in enumerate(blocks(26)):
        for i in np.flatnonzero((x >= lo * 60) & (x <= hi * 60) & valid(t)):
            out.append(
                dict(
                    sector=26,
                    part=j + 1,
                    time=t[i],
                    ppm=y[i, 1],
                    **{k: np.interp(x[i], timing, v) for k, v in models},
                    forward="",
                )
            )
    t, y = readobs(56)
    spans = sorted(
        [
            r
            for r in source("cmforecast.csv")
            if (r["key"], r["way"], r["cycle"]) == ("sap", "1", "19")
        ],
        key=lambda r: float(r["peak"]),
    )
    for j, r in enumerate(spans):
        for v in source("cmreserve_flux.csv"):
            if v["key"] != "sap" or v["star"] != r["star"]:
                continue
            stamp = float(r["peak"]) + float(v["dt"]) / 1440
            i = np.argmin(abs(t - stamp))
            assert abs(t[i] - stamp) < 1e-8
            out.append(
                dict(
                    sector=56,
                    part=j + 1,
                    time=t[i],
                    ppm=y[i, 1],
                    forward=-float(v["model"]),
                )
            )
    write("cmreviewdata.csv", out)


if __name__ == "__main__":
    run()
