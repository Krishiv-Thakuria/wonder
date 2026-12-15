"""Use only the Kepler-271 samples near catalog transits that both searches excluded."""

from check4 import np, p, e, d, known, read, download, Path
from scipy.sparse import csr_matrix
from measure import write
import sys, csv

cad = 0.0204336
base = Path(__file__).parent


def table(name):
    with open(base / (name + ".csv")) as f:
        return list(csv.DictReader(f))


def hidden(data):
    t, q = data[:2]
    rows = []
    phase = np.array([((t - u + w / 2) % w - w / 2) / (h / 24) for w, u, h in known])
    for j, (per, center, hours) in enumerate(known):
        # Exclude overlap with another known planet, independently of the trial.
        sel = (abs(phase[j]) < 0.80) & (abs(np.delete(phase, j, axis=0)) > 1.10).all(
            axis=0
        )
        ns = np.rint((t - center) / per).astype(int)
        for n in np.unique(ns[sel]):
            take = np.flatnonzero(sel & (ns == n))
            if len(take) < 7 or len(np.unique(q[take])) != 1:
                continue
            x = phase[j, take]
            if x.min() > -0.43 or x.max() < 0.43:
                continue
            assert (abs(x) * hours / 24 < 0.85 * hours / 24 + 0.021).all()
            assert np.all(data[2, take] < 0.8)
            y = data[3:5, take].T
            flux = (y / np.mean(y, axis=0) - 1) * 1e6
            for m, i in enumerate(take):
                rows.append(
                    dict(
                        koi=j + 1,
                        cycle=n,
                        quarter=int(q[i]),
                        bkjd=t[i],
                        relative=x[m],
                        aperture=flux[m, 0],
                        core=flux[m, 1],
                    )
                )
    return rows


def nuisance(rows):
    # Orthonormal columns for intercept and slope in each catalog crossing.
    groups = {}
    sid = []
    x = []
    for r in rows:
        k = (int(r["koi"]), int(r["cycle"]))
        sid.append(groups.setdefault(k, len(groups)))
        x.append(float(r["relative"]))
    g = np.array(sid)
    x = np.array(x)
    n = len(x)
    count = np.bincount(g)
    xc = x - np.bincount(g, weights=x)[g] / count[g]
    const = 1 / np.sqrt(count[g])
    slope = xc / np.sqrt(np.bincount(g, weights=xc**2)[g])
    basis = csr_matrix(
        (
            np.r_[const, slope],
            (np.r_[np.arange(n), np.arange(n)], np.r_[g, g + len(count)]),
        ),
        shape=(n, 2 * len(count)),
    )
    assert np.max(abs((basis.T @ basis).toarray() - np.eye(basis.shape[1]))) < 1.0e-9
    # Shared piecewise-linear transit profiles, with separate shapes for each KOI.
    anchor = np.linspace(-0.8, 0.8, 13)
    hat = np.maximum(0, 1 - abs(x[:, None] - anchor) / (anchor[1] - anchor[0]))
    ids = np.array([int(r["koi"]) for r in rows])
    common = np.column_stack([hat * (ids[:, None] == i) for i in range(1, 6)])
    common -= basis @ (basis.T @ common)
    u, s, _ = np.linalg.svd(common, full_matrices=False)
    u = u[:, s > 1.0e-6]
    assert abs(basis.T @ u).max() < 1.0e-9
    return basis, u, g


def experiment(rows, trials=8192):
    t = np.array([float(v["bkjd"]) for v in rows])
    flux = np.array([[float(v["aperture"]), float(v["core"])] for v in rows])
    quarter = np.array([int(v["quarter"]) for v in rows])
    assert len(t) == len(set(t))
    B, U, g = nuisance(rows)

    def project(y):
        return y - B @ (B.T @ y) - U @ (U.T @ y)

    res = project(flux)
    phase = (t - e + p / 2) % p - p / 2

    def area(dx):
        return np.clip((d / 2 - abs(dx)) / cad + 0.5, 0, 1)

    x = area(phase)
    n0 = len(set(np.rint((t[x > 0] - e) / p)))
    eff = project(x)
    assert abs(eff @ x - eff @ eff) < 1.0e-7
    yy = -eff @ res / (eff @ eff)
    print(
        "inputs",
        len(rows),
        "known crossings",
        len(set(g)),
        "quarters",
        len(set(quarter)),
        flush=True,
    )
    print(
        "covered",
        n0,
        "trials",
        sum(x > 0),
        "cadences",
        round(x.sum(), 3),
        "integrated",
        round(eff @ eff, 3),
        "effective",
        flush=True,
    )
    y_shift = flux - 40 * x[:, None]
    test = -eff @ project(y_shift) / (eff @ eff)
    assert abs(test - yy - 40).max() < 1.0e-6
    print("depth", yy, "injected", test, flush=True)
    # Cluster the uncertainty by quarter. Phase controls below shift the predicted time.
    err = res + eff[:, None] * yy
    blocks = []
    est = []
    for q in sorted(set(quarter)):
        take = quarter == q
        h = eff[take] @ eff[take]
        val = -eff[take] @ res[take]
        est.append(eff[take] @ err[take])
        blocks.append(
            dict(
                quarter=q,
                exposures=int((x[take] > 0).sum()),
                effective=h,
                aperture_numerator=val[0],
                core_numerator=val[1],
            )
        )
    se = np.sqrt((np.array(est) ** 2).sum(0) * len(est) / (len(est) - 1)) / (eff @ eff)
    print("quarter errors", se, flush=True)
    rng = np.random.default_rng(618271)
    draw = rng.uniform(0, p, (quarter.max() + 1, trials))
    controls = []
    for i in range(0, trials, 64):
        xp = area((phase[:, None] - draw[quarter, i : i + 64] + p / 2) % p - p / 2)
        # The local line components and shared transit components are orthogonal.
        norm = np.sqrt(
            np.maximum(
                0.0,
                (xp * xp).sum(0) - ((B.T @ xp) ** 2).sum(0) - ((U.T @ xp) ** 2).sum(0),
            )
        )
        assert norm.min() > 0
        z = -(xp.T @ res) / norm[:, None]
        for j, row in enumerate(z):
            controls.append(
                dict(
                    index=i + j, scale=norm[j], aperture_score=row[0], core_score=row[1]
                )
            )
    for j, col in enumerate(["aperture_score", "core_score"]):
        obs = yy[j] * np.sqrt(eff @ eff)
        a = np.array([v[col] for v in controls])
        print(
            col,
            "observed",
            round(obs, 1),
            "control sd",
            round(a.std(), 2),
            "exceed",
            int((a >= obs).sum()),
            "/",
            len(a),
            flush=True,
        )
    return blocks, controls


def omissions(rows):
    out = []
    for col, labels in [
        ("quarter", list(range(18))),
        ("koi", list(range(1, 6))),
        ("half", [0, 1]),
    ]:
        for label in labels:
            selected = [
                v
                for v in rows
                if (int(v["quarter"]) // 9 if col == "half" else int(v[col])) != label
            ]
            B, U, g = nuisance(selected)
            x = np.array([float(v["bkjd"]) for v in selected])
            box = np.clip((d / 2 - abs((x - e + p / 2) % p - p / 2)) / cad + 0.5, 0, 1)
            flat = box - B @ (B.T @ box) - U @ (U.T @ box)
            z = np.array([[v["aperture"], v["core"]] for v in selected], float)
            estimate = -flat @ z / (flat @ flat)
            out.append(
                dict(
                    drop=col,
                    index=label,
                    used=len(z),
                    effective=flat @ flat,
                    aperture=estimate[0],
                    core=estimate[1],
                )
            )
    for col in ("quarter", "koi", "half"):
        a = [r["aperture"] for r in out if r["drop"] == col]
        print(col, "drop range", min(a), max(a))
    write("hidden271omit.csv", out)


def verify():
    rows = table("hidden271blocks")
    trials = table("hidden271trials")
    assert len(trials) == 8192
    h = np.array([float(v["effective"]) for v in rows])
    for col in ["aperture", "core"]:
        a = np.array([float(v[col + "_numerator"]) for v in rows])
        z = np.array([float(v[col + "_score"]) for v in trials])
        y = a.sum() / h.sum()
        err = np.std(a - h * y, ddof=1) * np.sqrt(len(a)) / h.sum()
        print(
            col,
            "ppm",
            round(y, 3),
            round(err, 3),
            "exceed",
            sum(z >= y * np.sqrt(h.sum())),
        )


if __name__ == "__main__":
    if "--offline" in sys.argv:
        verify()
    else:
        if "--fetch" in sys.argv:
            download()
        raw = read()
        assert len(np.unique(raw[1])) == 18
        selected = hidden(raw)
        b, z = experiment(selected)
        omissions(selected)
        write("hidden271blocks.csv", b)
        write("hidden271trials.csv", z)
