"""Transit timing offsets for each component of GALEX J053939.1-283329."""

from datetime import datetime

from astropy.time import Time

from lateaudit import key, load
from lateprofile import np, write

tic = "32556882"
row = next(v for v in load("latestars.csv") if v["tic"] == tic)
clock = next(v for v in load("latechosen.csv") if key(v) == (tic, 1, 1))
p, e, width = [float(clock[k]) for k in ("new_p", "new_e", "d")]
training = np.array(
    [int(v["cycle"]) for v in load("again_train_events.csv.gz") if key(v) == key(clock)]
)
assert len(training) == 12
# Molina et al. 2026 table B.2. We take omega for the cool star.
# Sign checked against the cool star velocity maximum in Vos et al. 2019 fig. A8.
# Vos et al. table 2 for circular comparison, T0 is RV maximum for the sdB.
elements = {
    "M26": [
        (842, 1),
        (2455647, 17),
        (0.033, 0.005),
        (2.05, 0.12),
        (-9.80, 0.24),
        (6.72, 0.03),
    ],
    "V19": [(865, 6), (2454876, 21), (0.0, 0.0), (0.0, 0.0), (10.7, 1.0), (-7.9, 0.6)],
}


def ellipse(t, period, epoch, ecc, w, k):
    mean = 2 * np.pi * ((t - epoch) / period % 1)
    E = mean
    for _ in range(7):
        E = mean + ecc * np.sin(E)
    u = np.sqrt(1 - ecc * ecc)
    # Orbit projected onto the line of sight in light days.
    return (
        k
        * period
        * u
        / (2 * np.pi * 299792.458)
        * ((np.cos(E) - ecc) * np.sin(w) + u * np.sin(E) * np.cos(w))
    )


def adjust(c, *pars):
    def lag(j):
        return ellipse(2457000 + e + j * p, *pars)

    y = lag(training)
    x = training - training.mean()
    slope = np.sum(x * y, axis=-1, keepdims=True) / np.dot(x, x)
    return lag(c) - np.mean(y, axis=-1, keepdims=True) - slope * (c - training.mean())


def predict(c, rng):
    z = np.zeros(len(c))
    yield "linear", z, z, z
    for solution, data in elements.items():
        mc = [rng.normal(m, s, (20000, 1)) for m, s in data]
        for k, host in enumerate(["sdB", "G"], start=4):
            pars = [data[j][0] for j in [0, 1, 2, 3, k]]
            a = adjust(c, *pars)
            b = adjust(c, *mc[:4], mc[k])
            low, high = np.percentile(b, [16, 84], axis=0)
            yield solution + "_" + host, a, low, high


def make():
    # A positive derivative means increasing distance. The cool star has a
    # velocity maximum (above the systemic RV) near HJD 2457900 in figure A8.
    for label, data in elements.items():
        pars = [data[j][0] for j in [0, 1, 2, 3, 5]]
        t = np.array([2456170.0, 2456606.0, 2457040.0, 2457471.0, 2457900.0])
        rv = (ellipse(t + 0.01, *pars) - ellipse(t - 0.01, *pars)) / 0.02 * 299792.458
        assert min(rv[::2]) > 4 and max(rv[1::2]) < -4
        print(label, "cool star RV relative to systemic", np.round(rv, 2))
    rng = np.random.default_rng(32556882)
    groups = {0: training}
    show = {}
    for f in row["hold"].split():
        sec = int(f.split("-")[1][1:])
        start = (
            Time(datetime.strptime(f[4:17], "%Y%j%H%M%S"), scale="utc").tdb.jd - 2457000
        )
        c = np.arange(
            int(np.floor((start - e) / p)) - 1, int(np.ceil((start + 35 - e) / p)) + 2
        )
        groups[sec] = c
        show[sec] = np.argmin(abs(e + p * c - start - 13))
    cycles = np.concatenate(list(groups.values()))
    rows = []
    for label, a, low, high in predict(cycles, rng):
        i = 0
        for sec, c in groups.items():
            if sec:
                j = i + show[sec]
                print(
                    sec,
                    label,
                    cycles[j],
                    np.round(1440 * np.array([a[j], low[j], high[j]]), 2),
                )
            else:
                assert (
                    abs(np.sum(a[: len(c)] * c)) < 1e-8
                    and abs(a[: len(c)].sum()) < 1e-8
                )
            for k in c:
                assert cycles[i] == k
                rows.append(
                    {
                        "sector": sec,
                        "host": label,
                        "cycle": k,
                        "mid": e + p * k + a[i],
                        "minutes": a[i] * 1440,
                        "rv16": low[i] * 1440,
                        "rv84": high[i] * 1440,
                    }
                )
                i += 1
    write("delay325.csv", rows)


if __name__ == "__main__":
    make()
