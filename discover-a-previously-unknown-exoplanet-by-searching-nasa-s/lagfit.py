"""Measure the location of the known planet across sectors independently of the brightening search."""

from lag431 import read, write, base, segments, np, folder, mask


def fit():
    k = "31374837"
    fields, jobs, _ = segments()
    star = next(v for v in fields[k] if v["pl_name"] == "TOI-431 b")
    e0 = float(star["pl_tranmid"]) - 2457000
    p0 = float(star["pl_orbper"])
    d = float(star["pl_trandur"]) * 60
    u = np.arange(-45, 130.01, 0.5)
    rows = []
    coeff = []
    epochs = []
    for f in jobs[k]:
        with np.load(folder / (f + ".npz")) as h:
            a = h["a"]
        t = a[:, 0]
        use = mask(t, fields[k], ignore="TOI-431 b")
        cycle = np.rint((t - e0) / p0).astype(int)
        dt = (t - e0 - cycle * p0) * 1440
        stack = []
        for i in np.unique(cycle):
            keep = (i == cycle) & use & (dt >= -150) & (dt <= 225)
            x = dt[keep]
            b = a[keep, 1:3]
            b = b / np.median(b, axis=0) if len(b) else b
            if (
                (x < -85).sum() < 18
                or (x > 170).sum() < 18
                or ((x >= -85) & (x <= 170)).sum() < 100
            ):
                continue
            ref = (x < -85) | (x > 170)
            w = np.column_stack((np.ones(len(x)), x))
            line = w @ np.linalg.lstsq(w[ref], b[ref], rcond=None)[0]
            y = (line - b) * 1e6
            # Fixed trapezoid with 6 minutes of ingress and egress.
            shape = np.clip((d / 2 - abs(x[:, None] - u)) / 6, 0, 1)
            stack.append((i, shape.T @ y, (shape**2).sum(0)))
        assert len(stack) > 8
        epochs.append(np.mean([v[0] for v in stack]))
        ss = np.array([v[1] for v in stack])
        w = np.array([v[2] for v in stack])
        count = len(stack)
        mult = np.random.default_rng(72456 + int(f.split("-")[1][1:])).multinomial(
            count, [1 / count] * count, 2048
        )
        mult = np.vstack((np.ones(count), mult))
        best = (mult @ ss.reshape(count, -1)).reshape(len(mult), len(u), 2) / np.sqrt(
            np.maximum(1, mult @ w)
        )[:, :, None]
        centers = u[best.argmax(1)]
        coeff.append(centers)
        rows.append(
            dict(
                sector=f.split("-")[1],
                n=count,
                cycle=epochs[-1],
                corr_min=centers[0, 0],
                raw_min=centers[0, 1],
                corr_lo=np.percentile(centers[1:, 0], 16),
                corr_hi=np.percentile(centers[1:, 0], 84),
                raw_lo=np.percentile(centers[1:, 1], 16),
                raw_hi=np.percentile(centers[1:, 1], 84),
            )
        )
    write("lagtimes.csv", rows)
    signals = np.array(coeff)
    out = []
    for n in [3, 6]:
        w = np.column_stack([np.ones(n), epochs[:n]])
        c = (
            np.linalg.lstsq(w, signals[:n].reshape(n, -1), rcond=None)[0].reshape(
                2, -1, 2
            )
            / 1440
        )
        for j, label in enumerate(["corr", "raw"]):
            p = p0 + c[1, :, j]
            e = e0 + c[0, :, j]
            out.append(
                dict(
                    product=label,
                    sectors=n,
                    period=p[0],
                    epoch=e[0],
                    p16=np.percentile(p[1:], 16),
                    p84=np.percentile(p[1:], 84),
                )
            )
            print(
                label,
                n,
                "period",
                np.round([p[0], *np.percentile(p[1:], [16, 84])], 9),
                "observed minus forecast (min)",
                np.round(
                    signals[:, 0, j]
                    - (c[0, 0, j] + np.array(epochs) * c[1, 0, j]) * 1440,
                    2,
                ),
            )
    write("lagfit.csv", out)


if __name__ == "__main__":
    fit()
