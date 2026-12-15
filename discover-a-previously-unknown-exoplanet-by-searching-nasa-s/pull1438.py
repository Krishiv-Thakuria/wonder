"""Sensitivity of transit times of TOI-1438 b and c to a hypothetical inner companion."""

from astropy.constants import GM_earth, GM_sun, au
from measure import write
import numpy as np, subprocess
from io import BytesIO

# Hypothetical inner planet, known b, known c. Ephemerides refer to BJD TDB - 2457000.
p = np.array([2.461786288590368, 5.139670, 9.428089])
e = np.array([2668.781903926076, 1683.6256, 1689.9136])
e = e + np.rint((1684 - e) / p) * p
mu = 0.876 * GM_sun.value * 86400**2 / au.value**3
gm = GM_earth.value * 86400**2 / au.value**3


def times(ep, per, masses, h):
    inp = "1660 4100 " + str(h) + " " + str(mu) + "\n"
    inp += "\n".join(f"{a} {b} {c * gm}" for a, b, c in zip(per, ep, masses)) + "\n"
    data = np.loadtxt(
        BytesIO(subprocess.check_output(["./pull1438"], input=inp.encode()))
    )
    return [data[data[:, 0] == i, 1] for i in range(3)]


def match(mass=0, h=0.002, b=9.4, c=10.6):
    # Match each osculating system to the observed *mean* linear ephemerides.
    # A direct substitution of the observed periods introduces secular phase drift.
    ep = e.copy()
    per = p.copy()
    for iteration in range(8):
        t = times(ep, per, [mass, b, c], h)
        residual = []
        for i, a in enumerate(t):
            orbit = np.rint((a - e[i]) / p[i])
            assert np.all(np.diff(orbit) == 1.0)
            delta = a - (e[i] + orbit * p[i])
            slope, offset = np.polyfit(orbit, delta, 1)
            residual.extend([abs(offset), abs(slope * orbit[-1])])
            ep[i] -= offset
            per[i] -= slope
        if max(residual) * 86400 < 0.002:
            return t
    raise RuntimeError(residual)


def run(h):
    results = [match(mass=x, h=h) for x in [0, 1, 5]]
    out = []
    for i, k in enumerate(["trial", "b", "c"]):
        t0, t1, t5 = [r[i] for r in results]
        orbit = np.rint((t0 - e[i]) / p[i]).astype(int)
        baseline = e[i] + orbit * p[i]
        for j, n in enumerate(orbit):
            out.append(
                dict(
                    body=k,
                    cycle=n,
                    btjd=baseline[j],
                    zero_sec=(t0[j] - baseline[j]) * 86400,
                    one_sec=(t1[j] - baseline[j]) * 86400,
                    five_sec=(t5[j] - baseline[j]) * 86400,
                    response_sec=(t1[j] - t0[j]) * 86400,
                )
            )
        print(
            k,
            "rms seconds",
            *[
                round(x.std() * 86400, 4)
                for x in [t0 - baseline, t1 - t0, (t5 - t0) / 5]
            ],
            "max",
            round(abs(t1 - t0).max() * 86400, 4),
            flush=True,
        )
    return out


def check():
    for h in [0.002, 0.001]:
        signal = times(e, p, [0, 0, 0], h)
        err = (
            max(
                np.max(abs(((t - a + b / 2) % b) - b / 2))
                for t, a, b in zip(signal, e, p)
            )
            * 86400
        )
        print("massless error seconds", h, err, flush=True)
        assert err < 0.7
    first = run(0.002)
    second = run(0.001)
    assert len(first) == len(second)
    for k in ["zero_sec", "one_sec", "five_sec", "response_sec"]:
        err = max(abs(a[k] - b[k]) for a, b in zip(first, second))
        print(k, "max step difference", err)
        assert err < 0.1
    write("pull1438.csv", second)


if __name__ == "__main__":
    check()
