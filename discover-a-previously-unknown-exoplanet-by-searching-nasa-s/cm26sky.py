"""Refit the spatial distribution of light independently of the pipeline sky level."""

from cm26image import np, source, stamp, fits, write, regression
import sys


def run():
    H = stamp(26)
    with fits.open(H["file"]) as h:
        a = h[1].data
        bg = a["FLUX_BKG"][(a["QUALITY"] == 0) & np.isfinite(a["TIME"])].astype(float)
    # Original flux (after sky removal) plus the reported, pixel-specific sky.
    # The raw detector processing and flat-field are unchanged.
    X, Y = H["xx"], H["yy"]
    fixed = [H["template"], np.ones_like(X), X, Y]
    neigh = H["src"][1:]
    gy, gx = np.gradient(H["template"])
    regions = {
        "hump": [(90, 150), (163, 216), (332, 411)],
        "core": [(90, 150), (276, 326), (349, 425)],
        "near": [(217, 260), (276, 326), (341, 390)],
    }
    out = []
    stamps = []
    scale = H["scale"]
    aperture = np.sum(H["template"][H["disc"]])
    for label, spans in regions.items():
        for point in (True, False):
            for n in range(-24, 25):
                # Identical time contrasts on both target and sky pixels.
                raw = regression(H, bg, spans, n, label, point)
                if raw is None:
                    continue
                v, diff, err = raw
                _, sky, _ = regression(dict(H, pix=bg), bg, spans, n, label, point)
                for kind, image in (("cal", diff), ("restored", diff + sky)):
                    for model, A in [
                        ("plane", fixed),
                        ("nearby", fixed + list(neigh)),
                        ("motion", fixed + [gx, gy]),
                        ("both", fixed + list(neigh) + [gx, gy]),
                    ]:
                        take = (np.hypot(X, Y) <= 4.6) & (err > 0)
                        W = np.column_stack([a[take] / err[take] for a in A])
                        y = image[take] / err[take]
                        inv = np.linalg.pinv(W)
                        b = inv @ y
                        fit = np.einsum("i,ijk->jk", b, A)
                        res = y - W @ b
                        se = np.linalg.norm(inv[0]) * aperture
                        rms = np.sqrt(res @ res / (len(res) - len(b)))
                        out.append(
                            dict(
                                feature=label,
                                point=int(point),
                                shift=n,
                                kind=kind,
                                model=model,
                                ppm=b[0] * aperture,
                                noise=se,
                                rms=rms,
                                offset=b[1],
                                near=b[4] if model in ("both", "nearby") else "",
                                faint=b[5] if model in ("both", "nearby") else "",
                            )
                        )
                        if kind == "restored" and model == "plane" and point and not n:
                            for j, i in zip(*np.where(take)):
                                stamps.append(
                                    dict(
                                        feature=label,
                                        row=j,
                                        col=i,
                                        pixel=image[j, i],
                                        sky=sky[j, i],
                                        plane=fit[j, i] - b[0] * A[0][j, i],
                                        model=b[0] * A[0][j, i],
                                        err=err[j, i],
                                    )
                                )
    write("cm26sky.csv", out)
    write("cm26sky_pixels.csv", stamps)


def report():
    d = source("cm26sky.csv")
    for label in ("hump", "core", "near"):
        for model in ("plane", "nearby", "motion", "both"):
            a = [
                r
                for r in d
                if r["feature"] == label
                and r["model"] == model
                and r["kind"] == "restored"
                and r["point"] == "1"
            ]
            t = next(r for r in a if r["shift"] == "0")
            delta = float(t["ppm"])
            direction = 1 if label == "hump" else -1
            noise = np.std([float(r["ppm"]) for r in a if r["shift"] != "0"], ddof=1)
            print(
                label,
                model,
                round(delta),
                round(float(t["noise"])),
                round(noise),
                round(float(t["rms"]), 2),
                1 + sum(direction * (float(r["ppm"]) - delta) > 0 for r in a),
            )


if __name__ == "__main__":
    if "--full" in sys.argv:
        run()
    report()
