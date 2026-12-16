"""Test sensitivity to the stellar clock measured from the large eclipses."""

from cmstellar import secondary, brentq
from cmjoint import data, source, write, array, statekeys, ep, pb, loss, np
from cmgeometry import binary_e, omega
from cmshape import ab, inc, ratio, re, rad, occult, residual, pair
from cmdynamics import fn, t0, mu
from functools import lru_cache

cos0 = binary_e * np.cos(omega)
sin0 = binary_e * np.sin(omega)


def binary(t, epoch, ec):
    ecc = np.hypot(sin0, ec)
    w = np.arctan2(sin0, ec)
    E = 2 * np.arctan(np.sqrt((1 - ecc) / (1 + ecc)) * np.tan(0.5 * (np.pi / 2 - w)))
    M = E - ecc * np.sin(E) + 2 * np.pi * (t - epoch) / pb
    E = M
    for _ in range(6):
        E = M + ecc * np.sin(E)
    a = np.cos(E) - ecc
    b = np.sqrt(1 - ecc**2) * np.sin(E)
    return -np.cos(w) * a + np.sin(w) * b, np.sin(w) * a + np.cos(w) * b


def elements(primary, second):
    epoch = ep + primary / 86400
    b = epoch + secondary + (second - primary) / 86400
    ec = brentq(lambda v: binary(b, epoch, v)[0], -0.01, 0.01)
    return epoch, ec


h = 0.075
lim = int(1500 / h) + 10


@lru_cache(maxsize=4)
def tab(epoch, ec):
    u = t0 + np.arange(-2 * lim, 2 * lim + 1) * h * 0.5
    return np.column_stack(binary(u, epoch, ec))


def light(t, sector, row, force, clock):
    grid = tab(*force)
    vec = array(row, statekeys)
    times = np.ascontiguousarray(t - t0, dtype="d")
    out = np.empty((len(t), 6))
    assert fn(h, lim, mu, ratio[0], grid, vec, len(times), times, out) == 0
    xp, yp, zp = out[:, :3].T
    yp = yp * np.sin(inc) + zp * np.cos(inc)
    if isinstance(clock, dict):
        x, y = np.empty(len(t)), np.empty(len(t))
        for s in np.unique(sector):
            q = sector == s
            x[q], y[q] = binary(t[q], *clock[s])
    else:
        x, y = binary(t, *clock)
    assert np.all(zp > 0)
    loss = np.zeros(len(t))
    for r, f, l in zip(rad, [-ratio[0], ratio[1]], [0.545, 0.455]):
        sep = ab / r * np.hypot(xp - f * x, yp - f * y * np.cos(inc))
        loss += 1.0e6 * l * occult(sep, float(row["earth"]) * re / r, 0.45, 0.0)
    return loss


def run():
    results = []
    stats = source("cmstellarsectors.csv")
    a, b = np.array([[float(r[k + "_sap"]) for r in stats] for k in ("prim", "sec")])
    common = elements(np.median(a), np.median(b))
    specific = {
        int(r["sector"]): elements(float(r["prim_sap"]), float(r["sec_sap"]))
        for r in stats
    }
    print(
        "median timing corrections",
        np.median(a),
        np.median(b),
        "e cos omega",
        cos0,
        common[1],
        flush=True,
    )
    nominal = (ep, cos0)
    for tag, ref in [("sap", 6), ("pdc", 6), ("sap", 0), ("pdc", 0)]:
        observations = data(tag, ref)
        for row in source(f"cmquiet_{tag}{ref}.csv"):
            omit = row["omit"]
            if omit not in ("26", "none"):
                continue
            d = (
                observations
                if omit == "none"
                else observations[observations[:, 4] == 26]
            )
            t, x, y, sig, s, block, j = d.T
            ix = np.unique(j, return_inverse=True)[1]
            u = (t[:, None] + np.arange(-3, 4) * 2 / (7 * 1440)).ravel()
            sector = np.repeat(s, 7)
            refscore = loss(residual(x, y, sig, ix))
            for mode, gravity, shift in [
                ("published", nominal, nominal),
                ("sector", nominal, specific),
                ("common", common, common),
            ]:
                z = light(u, sector, row, gravity, shift).reshape(-1, 7).mean(1)
                gain = (refscore - loss(residual(x, y + z, sig, ix))).sum()
                if mode == "published":
                    assert abs(gain - float(row["test"])) < 0.015, (gain, row["test"])
                    prev = z

                def centroid(q, f):
                    return np.average(t[q], weights=f[q])

                times = []
                for k in np.unique(j):
                    q = k == j
                    if min(z[q].sum(), prev[q].sum()) > 1000:
                        times.append(86400 * abs(centroid(q, z) - centroid(q, prev)))
                results.append(
                    dict(
                        key=tag,
                        ref=ref,
                        group=row["group"],
                        omit=omit,
                        mode=mode,
                        gain=gain,
                        blocks=len(times),
                        max_seconds=max(times),
                        peak_change=np.max(abs(prev - z)),
                    )
                )
        print(
            tag,
            ref,
            [
                (v["group"], v["mode"], round(v["gain"], 2))
                for v in results[-18:]
                if v["omit"] == "26"
            ],
            flush=True,
        )
    write("cmretime.csv", results)


if __name__ == "__main__":
    run()
