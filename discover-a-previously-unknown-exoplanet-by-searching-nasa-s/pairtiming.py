"""Test extrapolation of the doubled-period fits on an earlier Pan-STARRS date.
Compare four fixed binary geometries, resampling the 30 TESS sectors.
"""

from beatlist import read, write
from pair6257 import grid, integrate, models, np, ratio
from pairbins import data, e, p


def shapes():
    return [r for r in read("pairglobal.csv") if r["train"] == "all"]


def make(r):
    return models(
        [float(r[k]) for k in ("t0", "drift", "q", "b", "ecc_signed")], 4.0, 1.0, 1.0
    )[0]


def extrapolate(btjd, r, t0, drift):
    n = round((btjd - e) / p)
    dx = (btjd - e - p * n) * 24 - (t0 + drift * (n - 80) / 80)
    i = (n + int(r["parity"])) % 2
    loss = np.interp(abs(dx), grid, make(r)[i], right=0)
    return n, dx, loss * (1 + ratio) / (ratio * 1e4)


def maps(r, c):
    t, y, sec, n, w, project, minutes = data(c)
    dt = np.arange(-150, 151) * 0.025
    h, d = np.meshgrid(np.arange(-36, 37) * 0.05, np.arange(-36, 37) * 0.05)
    idx = np.array(sorted(set(sec)))
    bank = np.zeros((len(idx), h.size))
    curves = make(r)
    factors = {
        (parity, mm): integrate(curves[parity], int(mm))
        for parity in [0, 1]
        for mm in np.unique(minutes)
    }
    for cycle in np.unique(n):
        pick = n == cycle
        assert np.ptp(minutes[pick]) == 0
        prof = factors[(int(cycle) + int(r["parity"])) % 2, minutes[pick][0]]
        t0 = t[pick]
        q = np.linalg.qr(np.column_stack([t0, np.ones(len(t0))]))[0]
        u = np.interp(abs(t0[:, None] - dt[None, :]), grid, prof, right=0)
        z = u - q @ (q.T @ u)
        score = -np.sum(w[pick, None] * z * (2 * y[pick, None] + z), axis=0)
        i = np.searchsorted(idx, sec[pick][0])
        bank[i] += np.interp(h.ravel() + d.ravel() * (cycle - 80) / 80, dt, score)
    assert len(bank) == 30
    return bank, h.ravel(), d.ravel()


def test():
    visits = [
        r
        for r in read("ps1checks.csv")
        if r["toi"] == "6257" and r["order"] == "1" and 55699 < float(r["mjd"]) < 55700
    ]
    assert len(visits) == 2
    out = []
    cases = shapes()
    for c in [0, 1]:
        matrices = []
        for i, r in enumerate(cases):
            a, h, d = maps(r, c)
            matrices.append(a)
            if int(r["col"]) == c:
                assert abs(max(a.sum(axis=0)) - float(r["train_gain"])) < 0.3
        mat = np.hstack(matrices)
        rng = np.random.default_rng(291022)
        counts = rng.multinomial(30, np.ones(30) / 30, size=4096)
        counts = np.vstack([np.ones(30), counts])
        j = np.concatenate(
            [
                (counts[i : i + 128] @ mat).argmax(axis=1)
                for i in range(0, len(counts), 128)
            ]
        )
        model, phase = np.divmod(j, len(h))
        print(
            c,
            "shapes",
            np.bincount(model, minlength=4),
            "timings on edge",
            sum((abs(h[phase]) > 1.79) | (abs(d[phase]) > 1.79)),
            flush=True,
        )
        for v in visits:
            when = float(v["btjd"])
            for kind in ["fixed", "four"]:
                if kind == "fixed":
                    ref = max(
                        (i for i, r in enumerate(cases) if int(r["col"]) == c),
                        key=lambda i: float(cases[i]["train_gain"]),
                    )
                    ids = np.full(len(model), ref)
                    phases = np.concatenate(
                        [
                            (counts[i : i + 128] @ matrices[ref]).argmax(axis=1)
                            for i in range(0, len(counts), 128)
                        ]
                    )
                else:
                    ids, phases = model, phase
                deficit = np.zeros(len(ids))
                for i, r in enumerate(cases):
                    use = ids == i
                    cycle, dx, lost = extrapolate(
                        when, r, h[phases[use]], d[phases[use]]
                    )
                    deficit[use] = lost
                z = deficit[1:]
                best = cases[ids[0]]
                _, offset, nominal = extrapolate(
                    when, best, float(best["t0"]), float(best["drift"])
                )
                record = dict(
                    col=c,
                    mode=kind,
                    image=v["image"],
                    cycle=cycle,
                    hours=offset,
                    nominal=nominal,
                    on_grid=deficit[0],
                    mid=np.median(z),
                    above0=np.mean(z > 0),
                    above10=np.mean(z >= 10),
                    above15=np.mean(z >= 15),
                    above20=np.mean(z >= 20),
                    edge=np.mean(
                        (abs(h[phases[1:]]) > 1.79) | (abs(d[phases[1:]]) > 1.79)
                    ),
                )
                print(
                    c,
                    kind,
                    cycle,
                    np.round(
                        [
                            offset,
                            nominal,
                            np.median(z),
                            record["above10"],
                            record["above15"],
                        ],
                        3,
                    ),
                    flush=True,
                )
                out.append(record)
    write("pairtiming.csv", out)


if __name__ == "__main__":
    test()
