"""Can the split-in-time search find sources that gradually appear or fade?"""

from turnsearch import (
    np,
    write,
    exposure,
    match,
    masks,
    light,
    proposals,
    Path,
    fields,
    source,
    sys,
)


def inject(k, stage):
    cat = masks()[0][k]
    known = [float(r["p"]) for r in cat]
    rho = float(cat[0]["rho"])
    rng = np.random.default_rng([int(k), 42840])
    while True:
        p = np.exp(rng.uniform(np.log(1.31), np.log(19.5)))
        if not match(p, known):
            break
    t0 = 850 + rng.uniform(-0.5, 0.5) * p
    # Radius selected separately from orbital period, with motion at
    # the circular speed using the catalog density. Linear limb darkening.
    r = np.sqrt([130, 300][int(k) % 2] * 1e-6)
    d = 0.0757 * (p * 1.408 / rho) ** (1 / 3)
    speed = 2 / d

    def simulate(q, t):
        t = t[:, None] + np.arange(-4, 5) * (exposure / 9.0)
        x = speed * ((t - t0 + p / 2) % p - p / 2)
        if stage == "early":
            b = 1.0 + 0.00042 * (t - 850)
        else:
            b = 1.0 - 0.00042 * (t - 850)
        sep = np.sqrt(x * x + b * b)
        # Approximate the stellar limb as a line over the planet disk.
        u = np.clip((sep - 1) / r, -1, 1)
        fraction = (np.arccos(u) - u * np.sqrt(1 - u * u)) / np.pi
        scale = (0.45 + 0.55 * np.sqrt(np.maximum(0, 1 - sep**2))) / (1 - 0.55 / 3)
        return (r * r * fraction * scale * 1e6).mean(1)

    return t0, p, r, d, simulate


def control(k, files, stage):
    epoch, p, r, d, fn = inject(k, stage)
    a = light(k, files, fn)
    out = []
    for mode in [stage, "whole"]:
        predictions = proposals(k, a, mode)
        for v in predictions:
            if v["sign"] != 1:
                continue
            mid = 480 if stage == "early" else 1220
            target = epoch + round((mid - epoch) / p) * p
            # Use the predicted period when comparing centers.
            near = v["e"] + round((target - v["e"]) / v["p"]) * v["p"]
            off = near - target
            ok = abs(v["p"] - p) * 700 / p < d and abs(off) < 0.55 * d
            out.append(
                dict(
                    **v,
                    stage=stage,
                    truth=p,
                    epoch=epoch,
                    offset=off,
                    central=d,
                    nominal=r * r * 1e6,
                    hit=int(ok),
                )
            )
    print(
        k,
        stage,
        round(p, 4),
        *[
            max([u["hit"] for u in out if u["mode"] == m], default=-1)
            for m in [stage, "whole"]
        ],
        flush=True,
    )
    return out


def summary(table):
    for level in [130, 300]:
        group = [v for v in table if round(float(v["nominal"])) == level]
        both = {
            k
            for k in set(v["kic"] for v in group)
            if len({v["mode"] for v in group if v["kic"] == k}) == 2
        }
        cases = [v for v in group if v["kic"] in both and int(v["hit"])]
        first = {v["kic"] for v in cases if v["mode"] == v["stage"]}
        second = {v["kic"] for v in cases if v["mode"] == "whole"}
        print(
            level,
            len(both),
            len(first),
            len(second),
            len(first - second),
            len(second - first),
            flush=True,
        )


def run():
    cache = Path("added")
    cache.mkdir(exist_ok=True)
    choices = {
        r["kic"]: ["early", "late"][i % 2]
        for i, r in enumerate(source("turnfields.csv"))
    }
    out = []
    for k, files in fields("train").items():
        f = cache / (k + ".csv")
        if not f.exists():
            rows = control(k, files, choices[k])
            if rows:
                write(f, rows)
        if f.exists():
            out.extend(source(f))
    if "--partial" not in sys.argv:
        write("turnplant.csv", out)
    summary(out)


if __name__ == "__main__":
    run()
