"""Test the relation between flux slope and reported transit timing on different dates."""

from clockslopes import measure, timing, read, write, leg, np, sys, defaultdict


def values(rows, col):
    return np.array([float(v[col]) for v in rows])


def compare(a, b, period):
    t = values(a + b, "t")
    y = values(a + b, "oc")
    n = len(a)
    center = y[:n].mean()
    null = np.sum((y[n:] - center) ** 2)
    ph = (t - 800) * 2 * np.pi / period
    columns = [np.ones_like(t), (t - 800) / 750, np.sin(ph), np.cos(ph)]

    def gain(x):
        matrix = np.column_stack(x)
        coef = np.linalg.lstsq(matrix[:n], y[:n], rcond=None)[0]
        pred = matrix @ coef
        return 1 - np.sum((y[n:] - pred[n:]) ** 2) / null, coef, pred

    def amp(z):
        coeff = np.linalg.lstsq(np.column_stack(columns)[n:], z[n:], rcond=None)[0]
        return np.hypot(*coeff[2:])

    out = dict(
        held_amp=amp(y), sine_gain=gain(columns)[0], null_minutes=np.sqrt(null / len(b))
    )
    for k in ("slope", "raw", "level"):
        x = values(a + b, k)
        g, c, p = gain([columns[0], x])
        out[k + "_gain"] = g
        out[k + "_minutes_per_unit"] = c[1]
        out[k + "_resid_amp"] = amp(y - p)
        out[k + "_and_sine"] = gain(columns + [x])[0]
    return out


def run():
    eligible = read("clockslopes.csv")
    if "--offline" not in sys.argv:
        obs = timing()
        records = []
        for v in eligible:
            records.extend(measure(v, obs, part="test"))
        write("clocktestwindows.csv", records)
    groups = []
    for name, part in [("clockwings.csv", "train"), ("clocktestwindows.csv", "test")]:
        by = defaultdict(list)
        for r in read(name):
            assert leg(int(r["q"])) == part
            by[r["kic"]].append(r)
        groups.append(by)
    stars = {r["kic"]: r for r in read("beatstars.csv")}
    table = []
    for s in eligible:
        k = s["kic"]
        a, b = [g[k] for g in groups]
        assert len(a) == int(s["n"])
        if len(b) < 8 or len({v["q"] for v in b}) < 2:
            continue
        result = compare(a, b, float(stars[k]["cycle"]))
        table.append(
            dict(
                kic=k,
                anchor=s["anchor"],
                control=s["control"],
                train_n=len(a),
                test_n=len(b),
                train_both=min(float(s[k + "_gain"]) for k in ("slope", "raw")),
                **result,
            )
        )
    write("clocktest.csv", table)
    print(len(table), "assessed", sum(int(v["test_n"]) for v in table), "test values")
    for select in ("all", "positive in training"):
        z = [v for v in table if select == "all" or v["train_both"] > 0]
        print(
            select,
            len(z),
            "gain in both",
            sum(min(v["slope_gain"], v["raw_gain"]) > 0 for v in z),
            "sine",
            sum(v["sine_gain"] > 0 for v in z),
        )
        if select == "positive in training":
            for v in sorted(z, key=lambda u: -u["train_both"]):
                print(
                    v["kic"],
                    v["anchor"],
                    v["test_n"],
                    *[
                        round(v[f], 3)
                        for f in [
                            "train_both",
                            "slope_gain",
                            "raw_gain",
                            "sine_gain",
                            "slope_and_sine",
                            "held_amp",
                            "slope_resid_amp",
                        ]
                    ],
                )


if __name__ == "__main__":
    run()
