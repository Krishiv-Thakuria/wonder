"""Add known periodic delays to the released early residuals at actual observation dates."""

from pulsescan import (
    mass_scale,
    model,
    np,
    permitted,
    read,
    records,
    search,
    wave,
    write,
)


def run():
    rng = np.random.default_rng(301575)
    pool = records("pulseearly.csv")
    pred = records("pulsepred.csv")
    output = []
    for r in read("pulseinfo.csv"):
        k = r["name"]
        if k not in pred:
            continue
        rows = pool[k]
        grid = np.geomspace(22.0, 650.0, 5001)
        allowed = grid[permitted(1 / grid, r)]
        for j in range(3):
            p = allowed[int((j + rng.uniform(0.15, 0.85)) / 3 * len(allowed))]
            phase = rng.uniform(-np.pi, np.pi)
            t = np.array([float(v["t"]) for v in rows])
            for m in (0.001, 0.01):
                amp = m / mass_scale(p, 1.0)
                c, d = amp * np.cos(phase), amp * np.sin(phase)
                offset = wave(t, 1 / p, c, d)
                sim = [dict(**v) for v in rows]
                for a, g in zip(sim, offset):
                    for f in ["whitened", "delay"]:
                        a[f] = float(a[f]) + g
                fit, raw = model(sim, r)
                best = search(fit, raw, r)[0]
                guess = wave(t, 1 / best["period"], best["cos"], best["sin"])
                agreement = (
                    offset @ guess / (np.linalg.norm(offset) * np.linalg.norm(guess))
                )
                delta = abs(1 / best["period"] - 1 / p) * float(r["early_span"])
                factor = best["amplitude_us"] / amp
                success = delta <= 0.25 and agreement > 0.8 and 0.5 <= factor <= 1.5
                output.append(
                    dict(
                        name=k,
                        index=j,
                        period=p,
                        mass=m,
                        phase=phase,
                        amplitude_us=amp,
                        recovered_period=best["period"],
                        power=best["power"],
                        delta=delta,
                        alignment=agreement,
                        factor=factor,
                        success=int(success),
                    )
                )
    write("pulseinject.csv", output)
    for m in (0.001, 0.01):
        x = [r for r in output if r["mass"] == m]
        print(m, len(x), sum(r["success"] for r in x), flush=True)


if __name__ == "__main__":
    run()
