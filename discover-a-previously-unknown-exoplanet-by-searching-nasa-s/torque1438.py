"""Double-averaged circular torques and constraints from the b and c transit shapes."""

import sys

from astropy.constants import GM_earth, GM_jup
from numpy.polynomial import legendre

from chordmodel import Events, duration, meta, sample
from pull1438 import gm, mu, np, p, write


def force(x, alpha, L=112):
    # x = dot product of ring normals. The potential kernel is the average
    # of 1/distance in units of the larger radius. Return its derivative.
    coef = np.zeros(L + 1)
    coef[0] = 1.0
    for j in range(2, L + 1, 2):
        coef[j] = coef[j - 2] * (alpha * (j - 1) / j) ** 2
    return legendre.legval(x, legendre.legder(coef))


def direct(x, alpha, n=240):
    # Numerically differentiate the integrand with respect to x, then integrate.
    u = (np.arange(n) + 0.5) * 2 * np.pi / n
    s = np.sin(u)[:, None] * np.sin(u)
    c = np.cos(u)[:, None] * np.cos(u)
    return np.mean(alpha * s / (1 + alpha**2 - 2 * alpha * (c + x * s)) ** 1.5)


def axes(P):
    return (mu * (P / (2 * np.pi)) ** 2) ** (1 / 3)


def speed(i, period, mass, cosI, crossZ):
    # Rate of change in cos(i) per year as seen from Earth.
    a = axes(p[i])
    aj = axes(period)
    hi, lo = max(a, aj), min(a, aj)
    return mass * gm / (hi * np.sqrt(mu * a)) * force(cosI, lo / hi) * crossZ * 365.25


def to_time(i):
    b = meta[i][2]
    return (duration(i, b + 1e-6) - duration(i, b - 1e-6)) / 2e-6


def maxima():
    rows = []
    # This envelope ignores transit visibility and allows every ring orientation.
    z = np.linspace(-1, 1, 20001)
    for i in [1, 2]:
        for P, m, tag in [
            (p[3 - i], (10.6 if i == 1 else 9.4), "bc"),
            (p[0], 1.0, "trial"),
            (7.6 * 365.25, 2.1 * GM_jup.value / GM_earth.value, "outer"),
        ]:
            alpha = min(axes(p[i]), axes(P)) / max(axes(p[i]), axes(P))
            for x in [-0.99, -0.33, 0, 0.70, 0.99, 1.0]:
                assert np.isclose(
                    force(x, alpha), direct(x, alpha), rtol=5e-9, atol=2e-14
                )
            rate = meta[i][1] * abs(speed(i, P, m, z, np.sqrt(1 - z * z)))
            j = np.argmax(rate)
            r = dict(
                body="bc"[i - 1],
                source=tag,
                P=P,
                massEarth=m,
                max_bdot=rate[j],
                max_dT=rate[j] * abs(to_time(i)),
                incl_deg=np.degrees(np.arccos(abs(z[j]))),
            )
            print(r, flush=True)
            rows.append(r)
    write("torquemax.csv", rows)


def link(opposite):
    # Fix the projected impact parameters to the published values. Reversing both
    # signs and changing the node leaves the same set of duration changes.
    b = meta[1][2] / meta[1][1]
    c = meta[2][2] / meta[2][1] * (-1 if opposite else 1)
    d = np.linspace(-np.pi, np.pi, 7201)
    s = np.sqrt((1 - b * b) * (1 - c * c))
    cosI = b * c + s * np.cos(d)
    cross = s * np.sin(d)
    db = meta[1][1] * speed(1, p[2], 10.6, cosI, cross)
    dc = meta[2][1] * np.sign(c) * speed(2, p[1], 9.4, cosI, -cross)
    l1 = 9.4 * np.sqrt(axes(p[1]))
    l2 = 10.6 * np.sqrt(axes(p[2]))
    assert np.max(abs(l1 * db / meta[1][1] + l2 * np.sign(c) * dc / meta[2][1])) < 1e-14
    return np.degrees(d), np.degrees(np.arccos(cosI)), db, dc


class Profile(Events):
    def shape(self, q):
        q = q.copy()
        q[1] = self.force
        return super().shape(q)


def profiles():
    rows = []
    for i in [1, 2]:
        s = Profile(sample("phot"), i, 1)
        for rate in np.arange(-30, 31) * 0.0005:
            s.force = rate
            row, _ = s.fit(True, True, False)
            rows.append(
                dict(
                    body="bc"[i - 1],
                    rate=rate,
                    cost=row["cost"],
                    active=row["active"],
                    impact=row["impact"],
                    amp=row["amplitude"],
                    amp_rate=row["amp_rate"],
                )
            )
        print(i, min(rows[-61:], key=lambda r: r["cost"]), flush=True)
        write("torqueprofile.csv", rows)
    out = []
    for opp in [False, True]:
        d, I, x, y = link(opp)
        for z in [1.0, 1.5]:
            bx, cy = (x, y) if z == 1 else (0.8 * x, 1.2 * y)
            total = 0.0
            for body, r in zip("bc", [bx, cy]):
                values = [k for k in rows if k["body"] == body]
                total = total + np.interp(
                    r,
                    [k["rate"] for k in values],
                    [k["cost"] for k in values],
                    left=np.inf,
                    right=np.inf,
                )
            # Show a low-inclination example of the best slope pair.
            j = np.argmin(np.where(I < 20, total, np.inf))
            assert np.min(total) >= total[j] - 0.01
            row = dict(
                opposite=int(opp),
                relative_ratio=z,
                node=d[j],
                I=I[j],
                rate_b=bx[j],
                rate_c=cy[j],
                improvement=total[len(d) // 2] - total[j],
            )
            print(row, flush=True)
            out.append(row)
    write("torquebest.csv", out)


if __name__ == "__main__":
    maxima()
    if "--quick" not in sys.argv:
        profiles()
