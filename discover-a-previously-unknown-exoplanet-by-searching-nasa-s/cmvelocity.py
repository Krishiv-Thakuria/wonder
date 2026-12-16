"""Look for a common radial velocity of both stars in Morales et al. 2009 Table 4."""

from cmspan import np, mu, inc, fn, ratio, t0, tabulate, array, statekeys, ab
from cmnext import fits
from cmclean import mass
from cmwindow import write, p, e
from astropy.constants import R_sun, M_sun, M_jup
from astropy.time import Time
from astropy.coordinates import get_body_barycentric, SkyCoord
import astropy.units as u
from astropy.utils import iers
import hashlib, requests, io

iers.conf.auto_download = False
url = "https://content.cld.iop.org/journals/0004-637X/691/2/1400/revision1/apj294891t4_mrt.txt"
sha = "96dfb7e99cabd80bf9b2055c813dd492df4c6ae1e31cc72284d8a6bb0fae3b63"
qj = M_jup.value / M_sun.value / mass.sum()


def data():
    r = requests.get(url, timeout=80)
    r.raise_for_status()
    assert hashlib.sha256(r.content).hexdigest() == sha
    hjed, a, ea, b, eb = np.loadtxt(io.BytesIO(r.content)).T
    assert len(hjed) == 233
    time = Time(hjed, format="jd", scale="tt")
    ray = SkyCoord(248.569, 57.1713, unit="deg").cartesian.xyz.value
    offset = (
        (ray @ get_body_barycentric("sun", time).xyz.to_value(u.au))
        * 499.004784
        / 86400.0
    )
    t = time.tdb.jd - 2457000 + offset
    night = np.floor(hjed).astype(int)
    assert max(np.ptp(t[night == k]) for k in np.unique(night)) < 0.7
    return t, a, b, night, ea, eb


def velocity(t, row, h=0.05):
    ti = np.ascontiguousarray(t - t0, dtype="d")
    lim = max(1, int(np.ceil(np.max(abs(ti)) / 500.0))) * int(np.ceil(500 / h)) + 10
    out = np.empty((len(ti), 6))
    assert (
        fn(
            h,
            lim,
            mu,
            ratio[0],
            tabulate(h, lim),
            array(row, statekeys),
            len(ti),
            ti,
            out,
        )
        == 0
    )
    # R toward observer -> reflex in direction of positive spectroscopic velocity
    return (
        (out[:, 5] * np.sin(inc) - out[:, 4] * np.cos(inc))
        * ab
        * R_sun.value
        / 86400000.0
    )


def evaluate(t, a, b, night, ea, eb, wave, method):
    y = ratio[1] * a + ratio[0] * b
    n = np.unique(night)
    G = (n[:, None] == night).astype(float)
    B = [np.ones(len(t)), a - b]
    if method == "fixed":
        B = B[:1]
    if method == "year":
        season = np.r_[0, np.cumsum(np.diff(t) > 100)]
        B = B[1:] + [season == k for k in np.unique(season)]
    if method == "curve":
        B.extend([t / 1000, (t / 1000) ** 2])
    if method == "blend":
        B.extend([((a - b) / 100) ** k for k in [2, 3, 4]])
    B = np.column_stack(B)
    inv = 1 / (G.sum(1) @ G)
    if method == "equal":
        inv = np.ones(len(t))
    if method == "weighted":
        inv = 1 / (0.7**2 + (ea * ratio[1]) ** 2 + (eb * ratio[0]) ** 2)
    if method == "separate":
        inv = inv * (abs(a - b) > 40)

    def project(z, w):
        coef = np.linalg.lstsq(w[:, None] ** 0.5 * B, w**0.5 * z, rcond=None)[0]
        return z - B @ coef

    def solve(w):
        z = project(wave, w)
        obs = project(y, w)
        return (w * z @ obs) / (w * z @ z)

    amplitude = solve(inv)
    leave = np.array([solve(inv * (night != k)) for k in n])
    stderr = (np.var(leave) * (len(leave) - 1)) ** 0.5
    z = project(wave, inv)
    obs = project(y, inv)
    rms = lambda v: np.sqrt(np.average(v**2, weights=inv))
    den = G @ (inv * z**2)
    num = G @ (inv * z * obs)
    return dict(
        method=method,
        samples=np.sum(inv > 0),
        nights=np.sum(den > 1.0e-12),
        estimate=amplitude,
        error=stderr,
        omit_low=min(leave),
        omit_high=max(leave),
        rms=rms(obs),
        template=rms(z),
        maxweight=max(den) / den.sum(),
    ), [
        dict(
            hjd=k,
            btjd=np.mean(t[night == k]),
            n=int((night == k).sum()),
            resid=np.mean(obs[night == k]),
            pred=np.mean(z[night == k]),
            fraction=den[i] / den.sum(),
            omit=leave[i],
        )
        for i, k in enumerate(n)
    ]


def run():
    obs = data()
    t = obs[0]
    print(len(t), len(np.unique(obs[3])), np.ptp(t), qj, flush=True)
    out = []
    for name, r in fits():
        wave = velocity(t, r) * qj / (1 + qj) ** (2 / 3)
        options = (
            [
                "night",
                "fixed",
                "equal",
                "weighted",
                "year",
                "curve",
                "blend",
                "separate",
            ]
            if name == "plane_sap6"
            else ["night"]
        )
        for method in options:
            item, per = evaluate(*obs, wave, method)
            print(
                name,
                method,
                *[
                    round(item[k], 4)
                    for k in [
                        "estimate",
                        "error",
                        "omit_low",
                        "omit_high",
                        "rms",
                        "template",
                    ]
                ],
                flush=True,
            )
            out.append(dict(path=name, **item))
            if name == "plane_sap6" and method == "night":
                write("cmvelnight.csv", per)
                fine = velocity(t, r, 0.025) * qj / (1 + qj) ** (2 / 3)
                print("step sensitivity", max(abs(fine - wave)), flush=True)
    write("cmvelsummary.csv", out)


if __name__ == "__main__":
    run()
