"""Cross-score five circular inversions on the observations of an omitted visit."""

from cminverse import points, read, write, period, epoch, center, least_squares, np
from cminputs import sectors, flux, mad
from astropy.constants import R_sun, GM_sun, R_earth
from scipy.linalg import cho_factor, cho_solve

mass = np.array([0.2307, 0.2136])
radii = np.array([0.2638, 0.2458])
light = np.array([0.545, 0.455])
rad = 1.4 * R_earth.value / R_sun.value


def constants(f):
    a = (GM_sun.value * mass.sum() * (86400 / (2 * np.pi * f)) ** 2) ** (
        1 / 3
    ) / R_sun.value
    amp = 1440 * np.cbrt(period / f**2) / (4 * np.pi)
    return a, amp


def asym(kind):
    return mass[::-1] / mass.sum() if kind else np.array([0.5, 0.5])


def targets():
    rows = [
        r for r in read("cminvcirc.csv") if r["key"] == "sap" and r["original"] == "0"
    ]
    for r in rows[:5]:
        for kind in (0, 1):
            for flip in range(1 + kind):
                a = np.array(
                    [
                        float(r["f"]),
                        float(r["phase"]) + 0.5 * flip,
                        (float(r["epoch"]) - epoch) * 1440,
                        (float(r["recurrence"]) - period) * 1440,
                    ]
                )
                yield int(r["rank"]), kind, flip, a


def fit(t, n, guess, kind):
    # Both possible assignments of the two observations to opposite sides.
    # Reuse the ordering rule in the equal-mass timing search.
    ratio = asym(kind)

    def cost(x):
        f, ph, b, g = x
        amp = constants(f)[1]
        v = np.sin(2 * np.pi * ((t - center) * f + ph))
        first = v.reshape(-1, 2).sum(1) >= 0
        side = np.column_stack([~first, first]).ravel().astype(int)
        return (
            1440 * (t - epoch - n * period)
            - b
            - g * n
            - 2 * amp * ratio[side] * (2 * side - 1) * v
        )

    f, ph = guess[:2]
    df = 0.16 / np.ptp(t)
    res = least_squares(
        cost,
        guess,
        bounds=(
            [f - df, ph - 0.18, -np.inf, -np.inf],
            [f + df, ph + 0.18, np.inf, np.inf],
        ),
        x_scale=[1e-5, 0.01, 10, 0.3],
        loss="soft_l1",
        f_scale=15,
    )
    return res.x, res.cost / 225


def signal(x, kind, u, n, c):
    f, ph, b, g = x
    a, amp = constants(f)
    time = u[:, None] + np.arange(-2, 3)[None, :] * 0.4
    path = (time - b - g * n) / (2 * amp)
    osc = np.sin(2 * np.pi * ((c - center + time / 1440) * f + ph))
    pred = np.zeros_like(time)
    for i, r in enumerate(asym(kind)):
        size = radii[i] if kind else np.mean(radii)
        frac = light[i] if kind else 0.5
        d = abs(path - (2 * i - 1) * r * osc) * a / size
        mu = np.sqrt(np.maximum(0, 1 - d * d))
        k = rad / size
        # Small occulting disk with a locally straight stellar limb.
        edge = np.clip((1 - d) / k, -1, 1)
        part = (np.arccos(-edge) + edge * np.sqrt(1 - edge * edge)) / np.pi
        pred += frac * k * k * part * (0.55 + 0.45 * mu) / 0.85
    return 1e6 * pred.mean(1)


def evaluate(u, y, models):
    # Marginalize a separate line in each half, at each variability level.
    white = mad(np.diff(y)[np.diff(u) < 2.5], scale="normal") / np.sqrt(2)
    out = []
    for sign in [-1, 1]:
        hit = sign * u > 0
        if not hit.any():
            continue
        z = u[hit]
        scaled = abs(z[:, None] - z[None, :]) * np.sqrt(3) / 120
        k = (1 + scaled) * np.exp(-scaled)
        base = np.column_stack([np.ones_like(z), z / 720])
        table = np.column_stack([-y[hit], models[hit]])
        for amp in (500, 1500, 3000):
            ch = cho_factor(amp**2 * k + white**2 * np.eye(len(z)))
            a = cho_solve(ch, base)
            res = table - base @ np.linalg.solve(a.T @ base, a.T @ table)
            w = cho_solve(ch, res[:, 1:])
            U = res[:, 0] @ w
            I = (res[:, 1:] * w).sum(0)
            out.append((sign, amp, U, I))
    return out


def run():
    t, n, s = points("sap", False)
    rows = []
    trials = list(targets())
    for visit in sectors:
        sel = s != visit
        assert sel.sum() == (26 if visit == 56 else 24)
        u, y, cycle, c = flux(visit, "sap")
        table = []
        curves = []
        for rank, kind, flip, g in trials:
            x, loss = fit(t[sel], n[sel], g, kind)
            curves.append(signal(x, kind, u, cycle, c))
            table.append(
                dict(
                    rank=rank,
                    unequal=kind,
                    flip=flip,
                    sector=visit,
                    loss=loss,
                    period=1 / x[0],
                    phase=x[1],
                    epoch=epoch + x[2] / 1440,
                    outer=period + x[3] / 1440,
                )
            )
        # Select which star leads based only on training residuals.
        for i, r in enumerate(table):
            r["chosen"] = int(
                i
                == min(
                    (
                        j
                        for j, v in enumerate(table)
                        if v["rank"] == r["rank"] and v["unequal"] == r["unequal"]
                    ),
                    key=lambda j: table[j]["loss"],
                )
            )
        for sign, amp, U, I in evaluate(u, y, np.column_stack(curves)):
            for i, row in enumerate(table):
                rows.append(
                    dict(
                        **row,
                        side=sign,
                        noise=amp,
                        U=U[i],
                        I=I[i],
                        gain=2 * U[i] - I[i],
                    )
                )
    write("cminvlight.csv", rows)
    summary = []
    for equal in (0, 1):
        for amp in (500, 1500, 3000):
            scores = []
            for rank in range(1, 6):
                parts = [
                    r
                    for r in rows
                    if r["rank"] == rank
                    and r["unequal"] == equal
                    and r["noise"] == amp
                    and r["chosen"]
                ]
                assert len(parts) == 28
                per = {
                    s: sum(r["gain"] for r in parts if r["sector"] == s)
                    for s in sectors
                }
                z = [r for r in parts if r["sector"] != 56]
                gain = sum(r["gain"] for r in z)
                scores.append(round(gain, 1))
                summary.append(
                    dict(
                        unequal=equal,
                        noise=amp,
                        rank=rank,
                        total=gain,
                        scale=sum(r["U"] for r in z) / sum(r["I"] for r in z),
                        positive=sum(g > 0 for s, g in per.items() if s != 56),
                        s52=per[52],
                        reserve=per[56],
                    )
                )
            print(equal, amp, scores, flush=True)
    write("cminvsum.csv", summary)


if __name__ == "__main__":
    run()
