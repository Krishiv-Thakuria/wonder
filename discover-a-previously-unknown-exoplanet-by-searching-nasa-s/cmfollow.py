"""Measure changes in the location of the CM Dra light deficit with time."""

from cmpixel import stamp, np, shift, pb, write, hashlib, Path, targets, get, held
from cmnext import fits, depth
from cmwindow import p, e
import sys
from scipy.stats import median_abs_deviation as mad

sectors = [16, 24, 25, 26, 52, 56, 57, 58, 59, *held, 86]


def response(H):
    # Zero point set by the observed stellar eclipse image in this visit.
    # Linear aperture attenuation for shifts of a fraction of a TESS pixel.
    P = H["P"]

    def get_offset(axis):
        dx, dy = np.linalg.solve(H["matrix"], axis)
        image = shift(H["template"], (dy, dx), order=1, mode="constant", cval=0)
        a, b, c = np.einsum("ijk,jk->i", P, image)
        return np.array([b, c]) / a

    jac = np.column_stack([(get_offset(v) - get_offset(-v)) / 8 for v in 4 * np.eye(2)])
    return jac


def measurement(H, cycle, traj):
    t = H["t"]
    T = e + p * cycle
    grid = np.arange(-1280, 1281) / 1440
    loss = depth(T + grid, traj, h=0.025).sum(0) / 1000
    ix = np.flatnonzero(loss > 0.10)
    assert len(ix) > 10
    starts = [g for g in np.split(ix, np.where(np.diff(ix) > 18)[0] + 1) if len(g) > 10]
    jac = response(H)
    for delta in range(-32, 33):
        x = t - (T + delta * pb)
        if x[0] > 1 or x[-1] < -1:
            continue
        h = np.interp(x, grid, loss, left=0.0, right=0.0)
        ok = H["finite"] & (H["outside"] > 0.053)
        off = np.min(
            [np.maximum(grid[k[0]] - x, x - grid[k[-1]]) for k in starts], axis=0
        )
        keep = ok & (off < 0.103)
        if (h[keep] > 0.10).sum() < 12:
            continue
        # Give separated crossing windows their own linear baselines.
        ids = np.flatnonzero(keep)
        chunks = np.split(ids, np.flatnonzero(np.diff(x[ids]) > 0.04) + 1)
        num = np.zeros(3)
        sig2 = np.zeros(3)
        weight = 0.0
        inside = 0
        blocks = 0
        for j in chunks:
            acc = j[h[j] > 0.1]
            base = j[h[j] < 0.01]
            if len(acc) < 8 or min((base < acc[0]).sum(), (base > acc[-1]).sum()) < 9:
                continue
            X = np.column_stack(
                [
                    np.ones(len(j)),
                    (x[j] - x[j].mean()) * 10,
                    H["pointing"][j] - np.mean(H["pointing"][j], axis=0),
                    -h[j],
                ]
            )
            v = H["pix"][j]
            f = np.einsum("ijk,jk->i", v, H["P"][0]) / H["scale"] * 1e6
            w = np.ones(len(j))
            for _ in range(4):
                A = np.linalg.pinv(X * w[:, None]) * w
                residual = f - X @ (A @ f)
                w = np.minimum(
                    1.0,
                    np.sqrt(
                        3.5
                        * mad(residual, scale="normal")
                        / np.maximum(abs(residual), 0.01)
                    ),
                )
            q = A[-1]
            eff = 1 / (q @ q)
            if eff < 6:
                continue
            img = np.einsum("i,ijk->jk", q, v) * 1e6 / H["scale"]
            var = (
                np.einsum("i,ijk->jk", q * q, H["err"][j] ** 2)
                * (1e6 / H["scale"]) ** 2
            )
            num += eff * np.einsum("ijk,jk->i", H["P"], img)
            sig2 += eff**2 * np.einsum("ijk,jk->i", H["P"] ** 2, var)
            weight += eff
            inside += len(acc)
            blocks += 1
        if weight < 6:
            continue
        a, b, c = num / weight
        u, v = np.linalg.solve(jac, [b, c])
        sd = np.sqrt(sig2) / weight
        yield dict(
            shift=delta,
            n=inside,
            blocks=blocks,
            eff=weight,
            amp=a,
            east=u,
            north=v,
            raw_e=b,
            raw_n=c,
            noise=sd[0],
            ne=sd[1],
            nn=sd[2],
        )


def run(secs):
    field = next(r for r in get(4) if int(r["source_id"]) == targets[0])
    files = []
    out = []
    for s in secs:
        H = stamp(s, include_reserve=True)
        file = H["file"]
        cycle = int(np.rint((np.median(H["t"]) - e) / p))
        # Choose the conjunction with the largest number of expected in-dip samples.
        main = dict(fits())["plane_sap6"]
        d = depth(H["t"], main, h=0.025).sum(0)
        ix = (d > 100) & (H["outside"] > 0.053)
        assert ix.sum() > 10, s
        cycle = int(np.rint((np.median(H["t"][ix]) - e) / p))
        J = response(H)
        files.append(
            dict(
                sector=s,
                file=file.name,
                sha=hashlib.sha256(file.read_bytes()).hexdigest(),
                year=H["year"],
                u=float(field["pmra"]) / 1000,
                v=float(field["pmdec"]) / 1000,
                xx=J[0, 0],
                xy=J[0, 1],
                yx=J[1, 0],
                yy=J[1, 1],
            )
        )
        for tag in ["plane_sap6", "tilt_sap6", "original"]:
            for r in measurement(H, cycle, dict(fits())[tag]):
                out.append(dict(sector=s, cycle=cycle, fit=tag, **r))
                if r["shift"] == 0:
                    print(
                        s,
                        tag,
                        cycle,
                        r["n"],
                        *np.round(
                            [
                                r[k]
                                for k in ["amp", "east", "north", "noise", "ne", "nn"]
                            ],
                            1,
                        ),
                        flush=True,
                    )
        save = "cmfollow" if secs == sectors else "follow_partial"
        write(save + ".csv", out)
        write(save + "files.csv", files)


if __name__ == "__main__":
    run([int(s) for s in sys.argv[1:]] or sectors)
