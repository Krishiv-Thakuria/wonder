"""Examine the decisive interval of sector 26 in the individual calibrated pixels."""

from cmpixel import np, stamp, source, write, pb, ep, fits


def regression(H, bk, intervals, n, feature, point):
    t = H["t"]
    dt = (t - 2011.0 - n * pb) * 1440
    masks = [
        (dt >= a) & (dt < b) & H["finite"] & (H["outside"] > 0.05) for a, b in intervals
    ]
    if min(m.sum() for m in masks) < 10:
        return
    use = np.any(masks, axis=0)
    X = [np.ones(use.sum()), (dt[use] - 250) / 120]
    if point:
        X.extend((H["pointing"][use] - np.mean(H["pointing"][use], axis=0)).T)
    X.append(masks[1][use].astype(float))
    w = np.linalg.pinv(np.array(X).T)[-1]
    if w @ w > 0.28:
        return
    # Apply the same temporal contrast to the calibrated counts and the
    # background that was removed by the telescope reduction.
    img = np.einsum("i,ijk->jk", w, H["pix"][use])
    back = np.einsum("i,ijk->jk", w, bk[use])
    var = np.einsum("i,ijk->jk", w * w, H["err"][use] ** 2)
    amp, x, y = np.einsum("ijk,jk->i", H["P"], img) * 1e6 / H["scale"]
    err = np.sqrt(np.einsum("ijk,jk->i", H["P"] ** 2, var)) * 1e6 / H["scale"]
    val = np.array([img[v].sum() for v in H["radii"]]) * 1e6 / H["rates"]
    bg = np.sum(back[H["sap"]]) * 1e6 / H["rates"][3]
    return (
        dict(
            feature=feature,
            point=int(point),
            shift=n,
            first=masks[0].sum(),
            middle=masks[1].sum(),
            last=masks[2].sum(),
            signed=amp,
            mx=x,
            my=y,
            sd=err[0],
            se=err[1],
            sn=err[2],
            sap=val[3],
            inner=val[0],
            wide=val[4],
            removed=bg,
        ),
        img * 1e6 / H["scale"],
        np.sqrt(var) * 1e6 / H["scale"],
    )


def run():
    from cmlong import reference

    H = stamp(26)
    t = H["t"]
    with fits.open(H["file"]) as h:
        a = h[1].data
        bk = a["FLUX_BKG"][(a["QUALITY"] == 0) & np.isfinite(a["TIME"])].astype(float)
    # Chosen after inspection. Upper limits on the right keep the following
    # stellar eclipse out of every comparison. Units are minutes past BTJD 2011.
    regions = {
        "hump": [(90, 150), (163, 216), (332, 411)],
        "core": [(90, 150), (276, 326), (349, 425)],
        "near": [(217, 260), (276, 326), (341, 390)],
    }
    detail = []
    images = []
    for label, spans in regions.items():
        for point in [True, False]:
            for n in range(-24, 25):
                got = regression(H, bk, spans, n, label, point)
                if got is None:
                    continue
                v, img, unc = got
                detail.append(v)
                if n == 0 and point:
                    for j, i in zip(*np.where(H["disc"])):
                        images.append(
                            dict(
                                feature=label,
                                row=j,
                                col=i,
                                diff=img[j, i],
                                sd=unc[j, i],
                                binary=H["template"][j, i],
                            )
                        )
    write("cm26image.csv", detail)
    write("cm26stamps.csv", images)
    cut = (t > 2011.025) & (t < 2011.314) & (H["finite"]) & (H["outside"] > 0.05)
    flux = H["pix"][:, H["sap"]].sum(1)
    y = (flux / np.median(flux) - 1) * 1e6
    u = t[cut]
    ref = reference(t, np.column_stack([y, y]), u, 6)[:, 0]
    bg = bk[:, H["sap"]].sum(1) * 1e6 / np.median(flux)
    rows = [
        dict(t=a, sap=b, ref=c, back=d, dx=z[0], dy=z[1])
        for a, b, c, d, z in zip(u, y[cut], ref, bg[cut], H["pointing"][cut])
    ]
    write("cm26light.csv", rows)


def report():
    rows = source("cm26image.csv")
    for label in ("hump", "core", "near"):
        for point in ("1", "0"):
            sel = [r for r in rows if r["feature"] == label and r["point"] == point]
            target = next(r for r in sel if r["shift"] == "0")
            d = float(target["signed"])
            sign = 1 if label == "hump" else -1
            rank = 1 + sum(float(v["signed"]) * sign > sign * d for v in sel)
            print(
                label,
                point,
                rank,
                len(sel),
                *[
                    round(float(target[k]))
                    for k in ("signed", "sap", "removed", "sd", "inner", "wide")
                ],
                np.round([float(target[k]) / d for k in ("mx", "my", "se", "sn")], 1),
            )


if __name__ == "__main__":
    import sys

    if "--full" in sys.argv:
        run()
    report()
