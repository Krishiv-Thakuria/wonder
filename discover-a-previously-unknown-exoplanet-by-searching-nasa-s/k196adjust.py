"""Sensitivity to removing a small best-fitting linear trend from every timing model."""

from k196compare import np, windows, source, measure, write


def run():
    cases = [
        (float(a["trial_mass"]), float(a["b_mass"]))
        for a in source("k196timing.csv")
        if float(a["b_mass"]) <= 5
    ]
    shifts = {}
    for r in source("k196centers_model.csv"):
        masses = float(r["trial_mass"]), float(r["b_mass"])
        if masses not in cases:
            continue
        shifts.setdefault((r["name"], int(r["cycle"])), {})[masses] = float(r["delay"])
    epoch, ramp = np.meshgrid(np.arange(-4, 5), np.arange(-4, 5))
    epoch, ramp = epoch.ravel(), ramp.ravel()
    offsets = {}
    for (k, n), values in shifts.items():
        scale = 3.0 if k == "b" else 7.5
        bias = scale * (epoch + ramp * (n / 34.0))
        dt = np.array([values[key] for key in cases])
        offsets[k, n] = (dt[:, None] + bias).ravel()
    stats = {}
    for (order, key, label, phase), u, w in measure(list(windows()), offsets):
        h = (order, key, label)
        if h not in stats:
            stats[h] = [np.zeros_like(u), np.zeros_like(w)]
        stats[h][0] += u
        stats[h][1] += w
    out = []
    for (order, key, label), (u, w) in stats.items():
        u = u.reshape(len(cases), -1)
        w = w.reshape(u.shape)
        h = u / np.sqrt(w)
        scale = 3.0 if label == "b" else 7.5
        best = h.max(1)
        for i, (mass, b) in enumerate(cases):
            j = h[i].argmax()
            out.append(
                dict(
                    order=order,
                    key=key,
                    name=label,
                    trial_mass=mass,
                    b_mass=b,
                    epoch=epoch[j] * scale,
                    ramp=ramp[j] * scale,
                    depth=u[i, j] / w[i, j],
                    score=best[i],
                    change=best[i] ** 2 - best[0] ** 2,
                )
            )
        print(
            order,
            key,
            label,
            round(best[0], 2),
            np.round(best[21:42:4] ** 2 - best[0] ** 2, 2),
        )
    write("k196adjust.csv", out)


if __name__ == "__main__":
    run()
