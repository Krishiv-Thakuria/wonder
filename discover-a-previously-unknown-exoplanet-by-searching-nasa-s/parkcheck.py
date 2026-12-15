"""Compare the fixed NANOGrav prediction on Parkes data at the original phase."""

from parkvisits import base, np, prediction, project, read, write
from pulsemodel import model


def assess(rows, mode, part, info):
    sample = [
        dict(r, whitened=r["standard"]) if mode == "standard" else r for r in rows
    ]
    data, _ = model(sample, info)
    t, w, q, y, f = data
    g = project(w * np.array([float(r["forecast"]) for r in rows]), q)
    scale = 1000 * np.hypot(float(prediction()["cos"]), float(prediction()["sin"]))
    coefficient = y @ g / (g @ g)
    errors = []
    for dt in (60, 120):
        b, j = np.unique(np.floor(t / dt), return_inverse=True)
        u = np.bincount(j, weights=g * (y - coefficient * g))
        errors.append(np.linalg.norm(u) / (g @ g) * np.sqrt(len(b) / (len(b) - 1)))
    gain = (2 * y @ g - g @ g) / (y @ y)
    assert abs((y + g) @ g / (g @ g) - coefficient - 1) < 1e-8
    print(
        mode,
        part,
        len(t),
        np.round(
            [
                coefficient,
                coefficient * scale,
                scale * errors[0],
                scale * errors[1],
                gain,
            ],
            5,
        ),
    )
    return dict(
        precision=mode,
        part=part,
        n=len(rows),
        days=len(set(np.floor(t + 0.5))),
        factor=coefficient,
        amp_ns=coefficient * scale,
        se60=scale * errors[0],
        se120=scale * errors[1],
        gain=gain,
    )


def run():
    info = next(x for x in read(base / "pulseinfo.csv") if x["name"] == "J1909-3744")
    rows = read("parkvisits.csv")
    assert sum(int(r["n"]) for r in rows) == 9644
    day = np.floor(np.array([float(r["t"]) for r in rows]) + 0.5)
    early = day <= np.median(np.unique(day))
    out = []
    for mode in ["decimal", "standard"]:
        for part, use in [
            ("all", np.ones(len(day), bool)),
            ("early", early),
            ("late", ~early),
        ]:
            out.append(
                assess([r for r, keep in zip(rows, use) if keep], mode, part, info)
            )
    write("parkcheck.csv", out)


if __name__ == "__main__":
    run()
