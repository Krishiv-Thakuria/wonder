"""Check masked dips against the faster rhythms of three red stars."""

from scipy.stats import median_abs_deviation as mad

from latechoose import merit
from lateosc import Path, base, collect, evaluate, np, read, write

# Leading frequencies of the light variations are near 3.90, 3.85 and 2.02 cycles/day.
stars = {"209463384": 3.90, "201467153": 3.85, "44795539": 2.02}


def smooth(r, n, harmonics, width):
    p = float(r["new_p"]) / n

    def estimate(name, t, y, mask):
        # Learn the intensity at the same phase from *other* cycles nearby.
        # No in-window observations enter the regressions.
        step = width / 2
        centers = np.arange(t[0], t[-1] + step, step)
        wt = np.zeros(len(t))
        prediction = np.zeros_like(y)
        for center in centers:
            lo, hi = np.searchsorted(t, [center - width, center + width])
            u = (t[lo:hi] - center) / width
            window = (1 - u**2) ** 2
            z = y[lo:hi]
            phase = 2 * np.pi * (t[lo:hi] - center) / p
            A = np.column_stack(
                [
                    u * 0 + 1,
                    u,
                    *[
                        fn(k * phase)
                        for k in range(1, harmonics + 1)
                        for fn in [np.sin, np.cos]
                    ],
                ]
            )
            good = mask[lo:hi].copy()
            if sum(good) < 100:
                continue
            for j in range(3):
                w = np.sqrt(window * good)[:, None]
                beta = np.linalg.lstsq(A * w, z * w, rcond=None)[0]
                residual = z - A @ beta
                scale = mad(residual[good], axis=0, scale="normal")
                good &= (abs(residual) < 5 * scale).all(1)
            prediction[lo:hi] += (A[:, 2:] @ beta[2:]) * window[:, None]
            wt[lo:hi] += window
        return prediction / np.maximum(1.0e-8, wt[:, None]), []

    return estimate


if __name__ == "__main__":
    rows = {r["tic"]: r for r in read(base / "latestars.csv")}
    Path("compact109").mkdir(exist_ok=True)
    inputs = []
    out = []
    stats = []
    for key, guess in stars.items():
        v = rows[key]
        for file in v["search"].split():
            collect(file)
        here = Path(f"latework/{key}.csv")
        allrows = (
            read(here)
            if here.exists()
            else [r for r in read(base / "laterotation_input.csv") if r["tic"] == key]
        )
        inputs.extend(allrows)
        # Check the strongest coarse peak and the best one by fixed ranking.
        for r in allrows:
            if r["sign"] != "1":
                continue
            if r["rank"] != "1" and merit(r) < max(
                merit(x) for x in allrows if x["sign"] == "1"
            ):
                continue
            n = round(float(r["new_p"]) * guess)
            if n < 2:
                continue
            print(key, n, flush=True)
            for h, days in [(1, 3.0), (3, 3.0), (5, 3.0), (3, 6.0)]:
                x, y, z = evaluate(v, r, smooth(r, n, h, days))
                out.append(dict(multiple=n, harmonics=h, days=days, **x))
                stats.extend(
                    dict(tic=key, multiple=n, harmonics=h, days=days, **s) for s in z
                )
    write("laterotation_input.csv", inputs)
    write("laterotation.csv", out)
    write("laterotation_sectors.csv", stats)
