"""Collect ranked short-period trials and count predictions of each sign."""

from rapidhost import stars, np, Path, write, subprocess, io
import csv


def injected():
    rng = np.random.default_rng(4298)
    t = np.arange(0, 60, 1 / 144)
    p = 0.54257
    y = rng.normal(0, 400, len(t)) - 240 * (abs((t - 0.12 + p / 2) % p - p / 2) < 0.02)
    s = t * 0 + 400
    buf = io.StringIO()
    np.savetxt(buf, np.column_stack([t, y, s]))
    a = np.loadtxt(
        io.BytesIO(
            subprocess.check_output(["./rapidbox"], input=buf.getvalue().encode())
        )
    )
    v, b, e, d = a[a[:, 1].argmax(), :4]
    x = abs((t - e + v / 2) % v - v / 2) < d / 2
    measured = (y[~x].mean() - y[x].mean()) / (
        400 * np.sqrt(1 / x.sum() + 1 / (~x).sum())
    )
    print("injection", v, b, measured)
    assert abs(v - p) < 0.0002 and abs(b - measured) < 0.01


def main():
    rows = []
    for line in stars:
        k = line.split()[0]
        for r in csv.DictReader(Path("ultra", k + ".csv").open()):
            r["hold"] = min(float(r["held_local"]), float(r["held_scatter"]))
            r["combined"] = min(float(r["rank"]), r["hold"])
            rows.append(r)
    rows.sort(key=lambda q: -q["combined"])
    write("rapid93.csv", rows)
    for sign in ("1", "-1"):
        subset = [q for q in rows if q["sign"] == sign and int(q["held_n"]) >= 5]
        print(
            sign,
            len(subset),
            sum(q["hold"] >= 3 for q in subset),
            sum(q["combined"] >= 3 for q in subset),
        )
        for q in subset[:6]:
            print(
                q["tic"],
                *[
                    round(float(q[k]), 4)
                    for k in ("period", "width", "ppm", "rank", "held_ppm", "hold")
                ],
            )


if __name__ == "__main__":
    injected()
    main()
