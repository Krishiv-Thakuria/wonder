"""Frozen four-window diagnostic on ground data, following cmhistory.py."""

from cmhistory import fits, data, usable, depth, np, write
from cmwindow import source
from scipy.stats import median_abs_deviation as mad


def measure(t, y, z, o):
    x = (t - t.mean()) / 0.1
    # Convert attenuation in ppm to differential magnitudes, units of mmag.
    h = -2500 * np.log10(1 - z * 1e-6)
    X = np.column_stack([np.vander(x, N=o + 1, increasing=True), h])
    q = np.linalg.pinv(X)[-1]
    residual = y - X @ (np.linalg.pinv(X) @ y)
    a = q @ y
    # The statistic refers to the mean attenuation in the core of this event.
    mass = h[z >= 500].mean()
    sig = np.sqrt(q @ q * (residual @ residual) / (len(x) - X.shape[1]))
    # Joint perturbations in groups of ten minutes, two offsets.
    errs = [sig]
    for shift in (0.0, 0.5):
        j = np.floor((t - t.min()) * 144 + shift).astype(int)
        groups = np.bincount(j, weights=q * residual)
        m = len(set(j))
        errs.append(np.sqrt(m / (m - 1) * sum(groups**2))) if m > 1 else None
    alt = y - X[:, :-1] @ np.linalg.lstsq(X[:, :-1], y, rcond=None)[0]
    b = y - h
    diff = b - X[:, :-1] @ np.linalg.lstsq(X[:, :-1], b, rcond=None)[0]
    return dict(
        order=o,
        n=len(t),
        expected=mass,
        measured=a * mass,
        white=sig * mass,
        scatter=max(errs) * mass,
        snr=a / max(errs),
        gain=alt @ alt - diff @ diff,
        residual=mad(residual, scale="normal"),
    )


def run():
    observations = {band: (t, y) for band, t, y in data(True)}
    models = dict(fits())
    out = []
    for r in source("cmhistorytimes.csv"):
        if int(r["n"]) < 4 or min(int(r[x]) for x in ("left", "right")) < 5:
            continue
        t, y = observations[r["band"]]
        center = (float(r["first"]) + float(r["last"])) / 2
        q = usable(t) & (abs(t - center) < 0.155)
        x = t[q]
        d = depth(x, models[r["fit"]], h=0.0125).sum(0)
        assert (d >= 500).sum() == int(r["n"])
        for order in (1, 2):
            fit = measure(x, 1000 * y[q], d, order)
            out.append(dict(fit=r["fit"], band=r["band"], cycle=r["cycle"], **fit))
            print(
                r["fit"],
                r["band"],
                order,
                np.round(
                    [
                        fit[k]
                        for k in ("expected", "measured", "scatter", "snr", "gain")
                    ],
                    3,
                ),
            )
    assert len(out) == 8
    write("cmoldtest.csv", out)


if __name__ == "__main__":
    run()
