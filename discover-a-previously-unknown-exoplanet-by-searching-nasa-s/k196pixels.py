"""Use target pixels and known transits to check the sky position of the Kepler-196 dip."""

from k196fetch import fits, sha256, Path, write
from daypairs import np, meta, source, exposure, mask, box, mad


def extract(r):
    path = Path(r["name"])
    assert sha256(path.read_bytes()).hexdigest() == r["sha"]
    with fits.open(path) as f:
        a = f[1].data
        inside = f[2].data
        b = f[2].header
        valid = inside & 1 > 0
        iy, ix = np.where(valid)
        xy = np.array([ix + 1 - b["CRPIX1"], iy + 1 - b["CRPIX2"]])
        pc = np.array([[b["PC1_1"], b["PC1_2"]], [b["PC2_1"], b["PC2_2"]]])
        loc = (pc @ xy) * 3600 * np.array([b["CDELT1"], b["CDELT2"]])[:, None]
        ap = (inside[valid] & 2) > 0
        core = np.linalg.norm(xy, axis=0) <= 1.25
        t = a["TIME"].astype(float)
        v = a["FLUX"][:, valid].astype(float)
        good = np.isfinite(t) & np.isfinite(v).all(1) & (a["QUALITY"] == 0)
        t, v = t[good], v[good]
        assert len(t) > 800 and core.any() and ap.any()
        median = np.median(v, axis=0)
        total = median.sum()
        photocenter = loc @ median / total
        norm = v / total * 1e6
        aperture = norm[:, ap].sum(1)
        sig = mad(np.diff(aperture), scale="normal") / np.sqrt(2)
        # Keep signed flux times position. Take the ratio only after summing multiple events.
        offsets = loc - photocenter[:, None]
        columns = np.column_stack(
            [
                aperture * total / median[ap].sum(),
                norm[:, core].sum(1) * total / median[core].sum(),
                norm.sum(1),
                norm[:, ~ap].sum(1),
                norm @ offsets.T,
            ]
        )
        return t, columns, sig, core.sum(), ap.sum(), len(median), photocenter


def events(t, v, sig, p, e, d, keep):
    half = max(3.4 * d, 0.45)
    for n in range(int(np.ceil((t[0] - e) / p)), int(np.floor((t[-1] - e) / p)) + 1):
        mid = e + n * p
        q = (abs(t - mid) < half) & keep
        x = t[q] - mid
        if len(x) < 10:
            continue
        a = box(x, p, d)
        if a.sum() < 0.45 * d / exposure:
            continue
        if min(sum((a == 0) & (x < 0)), sum((a == 0) & (x > 0))) < 3:
            continue
        A = np.column_stack([np.ones(len(x)), x / half, -a])
        y = v[q]
        wt = np.ones(len(x))
        for _ in range(5):
            H = np.linalg.pinv(A.T @ (wt[:, None] * A))
            L = H @ (A * wt[:, None]).T
            coeff = L @ y
            wt = 1 / np.sqrt(1 + ((y[:, 0] - A @ coeff[:, 0]) / (3 * sig)) ** 2)
        b = coeff[-1]
        err = sig * np.linalg.norm(L[-1])
        yield dict(
            cycle=n,
            mid=mid,
            error=err,
            sap=b[0],
            core=b[1],
            all=b[2],
            outside=b[3],
            east=b[4],
            north=b[5],
        )


def run():
    test, known, files = meta("6587002")
    clocks = [
        dict(
            name="trial", p=float(test["p"]), e=float(test["e"]), d=float(test["width"])
        )
    ]
    clocks.extend(
        dict(
            name=z["name"][-1], p=float(z["p"]), e=float(z["t"]), d=float(z["dur"]) / 24
        )
        for z in known
    )
    out = []
    det = []
    for r in source("k196files.csv"):
        t, v, sig, co, inside, num, center = extract(r)
        det.append(
            dict(
                q=r["q"],
                sample=r["sample"],
                n=len(t),
                core=co,
                aperture=inside,
                collected=num,
                east=center[0],
                north=center[1],
                sig=sig,
            )
        )
        for b in clocks:
            k = b["name"]
            keep = mask(t, [row for row in known if row["name"][-1] != k])
            if k != "trial":
                keep &= (
                    abs(
                        (t - clocks[0]["e"] + clocks[0]["p"] / 2) % clocks[0]["p"]
                        - clocks[0]["p"] / 2
                    )
                    > clocks[0]["d"] + exposure
                )
            for j in range(83 if k == "trial" else 1):
                ok = keep.copy()
                if j:
                    ok &= box(t - b["e"], b["p"], b["d"] * 1.5) == 0
                for z in events(
                    t, v, sig, b["p"], b["e"] + b["p"] * j / 83, b["d"], ok
                ):
                    out.append(dict(q=r["q"], sample=r["sample"], name=k, shift=j, **z))
        print(r["q"], len(t), len(out), flush=True)
    write("k196detector.csv", det)
    write("k196pixels.csv", out)


if __name__ == "__main__":
    run()
