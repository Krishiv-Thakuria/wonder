"""Do regular oscillations away from putative transits explain the measured losses?"""

from emberharmonic import (
    np,
    read,
    base,
    write,
    control,
    training,
    retrieve,
    measure,
    LombScargle,
    minimize_scalar,
)
from pathlib import Path


def models(t, y, ok):
    u = t - t.mean()
    a = y - np.median(y[ok], axis=0)
    A = [np.ones(len(t))]
    res = a.copy()
    for j in range(6):
        r = res[ok, 0]
        ls = LombScargle(u[ok], np.clip(r, *np.percentile(r, [0.25, 99.75])))
        f, pow = ls.autopower(
            minimum_frequency=1,
            maximum_frequency=600,
            samples_per_peak=5,
            method="fast",
        )
        i = np.argmax(pow)
        df = f[1] - f[0]
        rate = minimize_scalar(
            lambda v: -ls.power(v, method="cython"),
            bounds=(f[i] - df, f[i] + df),
            method="bounded",
            options={"xatol": 1.0e-8},
        ).x
        A.extend([np.cos(2 * np.pi * rate * u), np.sin(2 * np.pi * rate * u)])
        X = np.column_stack(A)
        B = np.linalg.lstsq(X[ok], a[ok], rcond=None)[0]
        res = a - X @ B
        yield (
            dict(
                mode=j + 1,
                f=rate,
                seconds=86400 / rate,
                power=pow[i],
                amp=np.linalg.norm(B[-2:, 0]),
            ),
            res,
        )


def run():
    table = []
    cases = read(base / "emberoutsideinput.csv")
    for v in cases:
        t, y, meta, sha = retrieve(v["file"])
        assert sha == v["sha"]
        mask = training(t, [v])
        old = measure(t, y, [v])[0]
        assert abs(old[0] - float(v["score"])) < 1.0e-5
        print(v["tic"], round(old[0], 2), sum(mask), len(t), flush=True)
        for mode, res in models(t, y, mask):
            z, d1, d2 = measure(t, res, [v])[0]
            ratio = float(v["period"]) * mode["f"]
            table.append(
                dict(
                    tic=v["tic"],
                    **mode,
                    cycles=ratio,
                    score=z,
                    loss_sap=d1,
                    loss_pdc=d2,
                    keep=sum(mask),
                    total=len(t),
                )
            )
            if mode["mode"] in (1, 6):
                print(
                    " ",
                    round(ratio, 5),
                    round(mode["seconds"], 2),
                    round(z, 2),
                    flush=True,
                )
    write("emberoutside.csv", table)


if __name__ == "__main__":
    run()
