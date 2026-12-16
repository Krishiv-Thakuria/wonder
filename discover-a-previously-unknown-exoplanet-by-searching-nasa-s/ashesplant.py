"""Add an edge-on external orbit to the fast photometry and re-run without giving it the period."""

from ashes import *
from model6257 import occult
from astropy.constants import R_earth


def put(t, y, meta, p, e, size):
    z = t[:, None] + np.linspace(-0.4, 0.4, 5) / 4320
    th = tau * (z - e) / p
    ph = tau * (z - ep) / pb
    radius = (p / pb) ** (2 / 3)
    loss = np.zeros_like(z)
    for k, r, f in zip([-model["ratio"], 1 - model["ratio"]], rad, [0.55, 0.45]):
        d = (
            np.hypot(
                radius * np.sin(th) - k * np.sin(ph),
                k * np.cos(ph) * np.cos(np.deg2rad(88.693)),
            )
            * sep
            / r
        )
        loss += (
            f
            * occult(d.ravel(), size * (R_earth / R_sun).value / r, 0.35, 0.0).reshape(
                z.shape
            )
            * (np.cos(th) > 0)
        )
    flux = meta["crowd"] * np.median(y[:, 0])
    return y - loss.mean(1)[:, None] * flux * np.array([1.0, 1.0 / meta["frac"]])


def main():
    t, y, meta = readobs(105)
    out = []
    dest = Path("ashplant")
    dest.mkdir(exist_ok=True)
    for i, (p, phase) in enumerate([(0.61491, 0.132), (1.4153, 0.62), (2.2384, 0.37)]):
        e = (t.min() + t.max()) * 0.5 + phase * p
        for size in [1.9, 1.0]:
            f = dest / f"{i}_{size:.1f}.csv"
            if not f.exists():
                data, _ = clean(105, t, put(t, y, meta, p, e, size))
                true = values(measure(data, model, np.array([[p, e]])), 1)[0][0]
                rows = scan(data)
                v = sorted(
                    (r for r in rows if r["sign"] == 1), key=lambda r: -r["score"]
                )
                best = -1000
                rank = 0
                for j, r in enumerate(v):
                    u, q = r["p"], r["e"]
                    off = (q - e + p / 2) % p - p / 2
                    if (
                        abs(u / p - 1) < 0.001
                        and max(
                            abs(off + round((x - q) / p) * (u - p))
                            for x in [t.min(), t.max()]
                        )
                        < r["width"]
                    ):
                        rank = j + 1
                        best = r["score"]
                        break
                record = dict(
                    p=p,
                    e=e,
                    earth=size,
                    true=true,
                    rank=rank,
                    score=best,
                    leading=v[0]["score"],
                )
                write(str(f), [record])
                print(record, flush=True)
            out.extend(read(f))
    write("ashesplant.csv", out)


if __name__ == "__main__":
    main()
