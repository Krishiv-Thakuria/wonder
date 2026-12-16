"""Compare gravitational timing hypotheses at fixed Kepler-196 transit widths."""

from daypairs import np, source, meta, readcurve, box, mask, mad, write


def windows():
    r, known, files = meta("6587002")
    for label, v, other, dur in [
        ("trial", r, known, float(r["width"])),
        ("b", known[0], known[1:], float(known[0]["dur"]) / 24),
    ]:
        period = float(v["p"])
        epoch = float(v["e"] if label == "trial" else v["t"])
        for f in files:
            t, y = readcurve(f)
            y = (y / np.median(y, axis=0) - 1.0) * 1e6
            noise = mad(np.diff(y, axis=0), axis=0, scale="normal") / np.sqrt(2)
            good = mask(t, other)
            if label == "b":
                good &= (
                    box(t - float(r["e"]), float(r["p"]), 3 * float(r["width"])) == 0
                )
            for n in range(
                int(np.ceil((t[0] - epoch) / period)),
                int(np.floor((t[-1] - epoch) / period)) + 1,
            ):
                mid = epoch + period * n
                g = good & (abs(t - mid) < 0.55)
                x = t[g] - mid
                if len(x) < 22 or min(sum(x < -0.2), sum(x > 0.2)) < 4:
                    continue
                a = box(x, period, dur)
                if a.sum() < 0.5 * dur / 0.020434:
                    continue
                yield label, n, f["sample"], x, y[g], period, dur, noise


def measure(records, offsets):
    # Weight each exposure against a robust line at the same times for all timing hypotheses.
    for order in [1, 2]:
        for channel, key in enumerate(["pdc", "sap"]):
            for label, n, phase, x, v, period, dur, noise in records:
                y = v[:, channel]
                A = np.vander(x, N=order + 1, increasing=True)
                sigma = noise[channel]
                w = np.ones(len(y))
                for _ in range(4):
                    P = np.eye(len(y)) - A @ np.linalg.pinv(A.T @ (w[:, None] * A)) @ (
                        A.T * w
                    )
                    z = P @ y
                    w = 1 / np.sqrt(1 + (z / (5 * sigma)) ** 2)
                P = np.eye(len(y)) - A @ np.linalg.pinv(A.T @ (w[:, None] * A)) @ (
                    A.T * w
                )
                template = (
                    box(x[None, :] - offsets[label, n][:, None] / 1440, period, dur)
                    @ P.T
                )
                numerator = -template @ (w * (P @ y)) / sigma**2
                denominator = template**2 @ w / sigma**2
                yield (order, key, label, phase), numerator, denominator


def run():
    # The five Earth mass ceiling keeps modeled mids within the analyzed windows.
    scenarios = [
        (float(a["trial_mass"]), float(a["b_mass"]))
        for a in source("k196timing.csv")
        if float(a["b_mass"]) <= 5
    ]
    assert len(scenarios) == 63
    clocks = {}
    for r in source("k196centers_model.csv"):
        masses = float(r["trial_mass"]), float(r["b_mass"])
        if masses not in scenarios:
            continue
        clocks.setdefault((r["name"], int(r["cycle"])), {})[masses] = float(r["delay"])
    offsets = {k: np.array([r[s] for s in scenarios]) for k, r in clocks.items()}
    assert max(abs(z).max() for z in offsets.values()) < 375
    stats = {}
    visits = list(windows())
    for k, u, w in measure(visits, offsets):
        if k not in stats:
            stats[k] = [0, np.zeros(len(u)), np.zeros(len(u))]
        stats[k][0] += 1
        stats[k][1] += u
        stats[k][2] += w
    out = []
    for (order, key, label, phase), row in list(stats.items()):
        if phase == "train":
            stats[order, key, label, "both"] = [
                a + b for a, b in zip(row, stats[order, key, label, "check"])
            ]
    for (order, key, label, phase), (n, u, w) in stats.items():
        h = u / np.sqrt(w)
        for i, (m1, m2) in enumerate(scenarios):
            out.append(
                dict(
                    order=order,
                    key=key,
                    name=label,
                    sample=phase,
                    trial_mass=m1,
                    b_mass=m2,
                    n=n,
                    depth=u[i] / w[i],
                    score=h[i],
                    change=h[i] ** 2 - h[0] ** 2,
                )
            )
    write("k196compare.csv", out)
    for order in [1, 2]:
        for key in ["pdc", "sap"]:
            for label in ["trial", "b"]:
                n, u, w = stats[order, key, label, "both"]
                h = u / np.sqrt(w)
                print(
                    order,
                    key,
                    label,
                    n,
                    scenarios[h.argmax()],
                    round(h.max(), 2),
                    round(h[0], 2),
                    "changes",
                    np.round(h[21:42:4] ** 2 - h[0] ** 2, 1),
                )


if __name__ == "__main__":
    run()
