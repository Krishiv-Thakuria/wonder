"""Use known circumbinary periods to test the sign and size of the moving-star correction."""

from cbflux import prepare, profile, read, np, amplitude, lookup, widths
from beatlist import write
import io, subprocess


def one(frame, lo, hi, d, need=4):
    head = f"0 {max(1, round(d / 0.08))} {need} {lo} {hi} {d}|".encode()
    z = subprocess.run(
        ["./cbfold"], input=head + frame.tobytes(), capture_output=True, check=True
    ).stdout
    if not z:
        return []
    data = np.loadtxt(io.BytesIO(z), ndmin=2)
    out = []
    for sign in (1, -1):
        rows = data[data[:, 1] == sign]
        if not len(rows):
            continue
        _, _, p, e, phase, score, n, nq = rows[rows[:, 5].argmax()]
        r = dict(
            sign=sign,
            period=p,
            epoch=e,
            phase=int(phase),
            score=score,
            n=int(n),
            nq=int(nq),
        )
        t, q, a = lookup(frame, r)
        out.append(
            dict(
                **r,
                positive=int(sum(a.min(1) > 0)),
                omit=min(a.sum(0) - a.max(0)) / np.sqrt(n - 1),
            )
        )
    return out


def control(v):
    series = prepare(v, "all")
    p = float(v["planet_p"])
    b = float(v["p"])
    rows = []
    for mu in [0, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, -0.25]:
        shift = amplitude(b, p / b, mu)
        table = profile(series, shift)
        for j, d in enumerate(widths):
            for z in one(table[j], p * 0.994, p * 1.006, d):
                rows.append(
                    dict(
                        kic=v["kic"],
                        planet=v["planet"],
                        nominal=p,
                        mu=mu,
                        shift=shift,
                        width=d,
                        **z,
                    )
                )
    return rows


def summary(g):
    print(g[0]["planet"], end=" ")
    for name, filter_by in [
        ("fixed", lambda r: r["mu"] == 0),
        ("moving", lambda r: r["mu"] > 0),
        ("reverse", lambda r: r["mu"] < 0),
    ]:
        rows = [r for r in g if filter_by(r) and r["sign"] == 1]
        if rows:
            z = max(rows, key=lambda v: v["score"])
            print(
                name,
                round(float(z["score"]), 2),
                z["mu"],
                round(float(z["period"]), 4),
                z["n"],
                end=" ",
            )
    print(flush=True)


def run():
    results = []
    for v in read("cbcontrols.csv"):
        z = control(v)
        summary(z)
        results += z
    write("cbpilot.csv", results)


if __name__ == "__main__":
    run()
