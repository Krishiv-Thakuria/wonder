"""Separate fits to isolated CM Dra dips without imposing the orbital geometry."""

from cmwindow import np, source, write
from scipy.optimize import least_squares
from scipy.stats import median_abs_deviation as mad
from model6257 import occult

grid = np.arange(0, 1.55, 0.0005)
profile = occult(np.hypot(0.5, grid * np.sqrt(0.75)), 0.055, 0.45, 0.0)
profile /= profile.max()


def transit(x, dx, dur):
    # Average over one two-minute exposure.
    offset = np.array([-0.8, -0.4, 0, 0.4, 0.8])
    z = abs(x[:, None] + offset - dx) * 2 / dur
    return np.interp(z, grid, profile).mean(1)


def one(row, a, key):
    x, y = np.array([[float(r["offset"]), float(r[key])] for r in a]).T
    width = float(row["minutes"])
    sig = mad(np.diff(y), scale="normal") / np.sqrt(2)

    def cost(r):
        dx, d, loss, base, slope = r
        return (y - base - x * slope + loss * transit(x, dx, d)) / sig

    bounds = ([-39, 18, 0, -10000, -100], [39, 100, 6300, 10000, 100])

    def fit(dx, d):
        return least_squares(
            cost,
            [dx, d, 1450, 0.0, 0.0],
            bounds=bounds,
            x_scale=[10, 20, 1000, 500, 5],
            loss="soft_l1",
            f_scale=1.7,
        )

    opt = min(
        [fit(t, width * f) for t in [-22, 0, 22] for f in [0.6, 1.0]],
        key=lambda r: r.cost,
    )
    dx, d, loss, b, s = opt.x
    err = np.sqrt(np.diag(np.linalg.pinv(opt.jac.T @ opt.jac)))

    def null(r):
        return (y - r[0] - x * r[1]) / sig

    no = least_squares(null, [0.0, 0.0], loss="soft_l1", f_scale=1.7)
    gain = 2 * (no.cost - opt.cost)
    return dict(
        sector=row["sector"],
        star=row["star"],
        cycle=row["cycle"],
        key=key,
        forecast=float(row["center"]),
        obs=float(row["center"]) + dx / 1440,
        expected=width,
        offset=dx,
        minutes=d,
        depth=loss,
        err_t=err[0],
        err_w=err[1],
        err_d=err[2],
        gain=gain,
        scatter=sig,
        base=b,
        slope=s,
        peak=max(y),
        n=len(x),
    )


def run():
    tab = source("cmresid.csv")
    out = []
    for row in source("cmwindow.csv"):
        if float(row["minutes"]) > 95 or row["sector"] == "15":
            continue
        a = [
            r for r in tab if r["center"] == row["center"] and r["star"] == row["star"]
        ]
        assert len(a) > 65
        for key in ["sap", "pdc"]:
            r = one(row, a, key)
            out.append(r)
            if key == "sap":
                print(
                    r["sector"],
                    r["star"],
                    *(
                        round(r[k], 1)
                        for k in [
                            "offset",
                            "err_t",
                            "minutes",
                            "err_w",
                            "expected",
                            "depth",
                            "err_d",
                            "gain",
                            "peak",
                        ]
                    ),
                    flush=True,
                )
    write("cmtimes.csv", out)


if __name__ == "__main__":
    run()
