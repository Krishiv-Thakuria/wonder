"""Fit circular transit silhouettes to individual observing eras and a linear drift."""

from functools import lru_cache
from pathlib import Path

from scipy.optimize import least_squares

from model6257 import occult
from pull1438 import e, np, p, write

meta = {1: (0.0341, 14.5, 0.956), 2: (0.0308, 21.6, 0.902)}
root = Path(__file__).resolve().parent


def sample(name):
    f = "chord" + name + ".csv.gz"
    return np.loadtxt(f if Path(f).exists() else root / f, delimiter=",", skiprows=1)


@lru_cache(None)
def grid(i, ld):
    r = meta[i][0]
    z = np.arange(0.60, 1.10, 0.00001)
    loss = -1e6 * occult(z, r, *ld)
    return z, loss, np.gradient(loss, z)


def duration(i, b, scale=1.0):
    radius, a, _ = meta[i]
    return (
        86400
        * p[i]
        / np.pi
        * np.arcsin(
            np.sqrt(
                np.maximum(0, (1 + radius) ** 2 - b * b) / ((a * scale) ** 2 - b * b)
            )
        )
    )


class Events:
    def __init__(
        self, a, i, col, era=0, degree=2, scale=1.0, ld=(0.395, 0.235), equal=False
    ):
        m = a[:, 0] == i
        if era:
            m &= np.digitize(a[:, 2], [35, 70]) + 1 == era
        a = a[m]
        _, n, sector, x = a[:, :4].T
        self.i = i
        self.col = col
        self.y = a[:, 4 + col]
        self.sig = a[:, 6 + col]
        self.years = (e[i] + p[i] * n - 2668.78) / 365.25
        if equal:
            self.sig = np.repeat(np.median(self.sig), len(n))
        self.x = x
        self.t = np.arange(-50, 51, 20)[None, :] + x[:, None]
        self.radius, self.a, self.b0 = meta[i]
        self.a *= scale
        self.scale = scale
        self.era = era
        self.sectors, h = np.unique(sector, return_inverse=True)
        self.h = h
        self.z, self.loss, self.grad = grid(i, ld)
        self.group, g = np.unique(
            np.column_stack([sector, n]), axis=0, return_inverse=True
        )
        self.g = g
        self.w = 2 * np.pi / (p[i] * 86400)
        mat = [np.ones(len(x)), x / 14400]
        if degree == 2:
            mat.append((x / 14400) ** 2)
        if a.shape[1] > 8:
            mat.extend(a[:, 8:10].T)
        mat = np.column_stack(mat)
        # Orthogonal projection onto per-event baseline, including pointing for pixels.
        idx = [np.nonzero(g == j)[0] for j in range(len(self.group))]
        self.local = [(r, np.linalg.qr(mat[r], mode="reduced")[0]) for r in idx]
        self.obs = self.project(self.y)

    def project(self, y):
        out = y.copy()
        for r, q in self.local:
            out[r] -= q @ (q.T @ y[r])
        return out

    def shape(self, q):
        # b intercept, b drift per year, timing offset and timing drift, relative scale
        b, rate, mid, slope, amp, adot = q
        v = (b + rate * self.years)[:, None]
        u = self.w * (self.t - (mid + slope * self.years)[:, None])
        s = np.sin(u)
        d = np.sqrt(v**2 + (self.a**2 - v**2) * s * s)
        f = np.interp(d, self.z, self.loss).mean(1)
        grad = np.interp(d, self.z, self.grad) / d
        scale = amp + adot * self.years
        bgrad = (grad * v * (1 - s * s)).mean(1) * scale
        tgrad = -(grad * (self.a**2 - v**2) * s * np.cos(u)).mean(1) * self.w * scale
        return scale * f, np.column_stack(
            [bgrad, bgrad * self.years, tgrad, tgrad * self.years, f, f * self.years]
        )

    def fit(self, amptrend=False, flat=False, verbose=True):
        free = [0, 2, 4]
        if self.era == 0:
            free.append(3)
            if amptrend:
                free.append(5)
            if not flat:
                free.append(1)
        ref = np.array([self.b0, 0.0, 0.0, 0.0, 1.0, 0.0])

        def full(x):
            q = ref.copy()
            q[free] = x
            return q

        previous = None

        def evaluate(x):
            nonlocal previous
            if previous is None or not np.array_equal(x, previous[0]):
                val, grad = self.shape(full(x))
                previous = (x.copy(), val, grad)
            return previous[1:]

        def obj(x):
            return (self.project(evaluate(x)[0]) - self.obs) / self.sig

        def jac(x):
            return self.project(evaluate(x)[1][:, free]) / self.sig[:, None]

        trials = []
        for rate in [0, -0.008, 0.008] if 1 in free else [0]:
            q = ref.copy()
            q[1] = rate
            lo = np.array([0.77, -0.02, -600, -180, 0.4, -0.15])
            hi = np.array([0.990, 0.02, 600, 180, 1.7, 0.15])
            f = least_squares(
                obj,
                q[free],
                jac=jac,
                bounds=(lo[free], hi[free]),
                x_scale="jac",
                ftol=1.0e-9,
                max_nfev=55,
            )
            trials.append(f)
        res = min(trials, key=lambda f: f.cost)
        if not res.success:
            raise RuntimeError(res.message)
        q = full(res.x)
        S = np.stack([np.bincount(self.h, weights=r * res.fun) for r in res.jac.T])
        inv = np.linalg.inv(res.jac.T @ res.jac)
        remap = np.eye(len(q))[:, free]
        M = len(self.sectors)
        cov = remap @ inv @ S @ S.T @ inv @ remap.T * M / (M - 1)
        error = np.sqrt(np.maximum(0, np.diag(cov)))
        profile_err = np.sqrt(np.maximum(0, np.diag(remap @ inv @ remap.T)))
        T = duration(self.i, q[0], self.scale)
        deriv = (
            duration(self.i, q[0] + 1e-5, self.scale)
            - duration(self.i, q[0] - 1e-5, self.scale)
        ) / 2e-5
        row = dict(
            body="bc"[self.i - 1],
            era=self.era,
            n=len(self.group),
            sectors=M,
            year=np.mean(self.years),
            cost=2 * res.cost,
            active=int(np.any(res.active_mask)),
            dur_s=T,
            dur_err=abs(deriv) * error[0],
            rate_syr=q[1] * deriv,
            rate_err=abs(deriv) * error[1],
            scale=self.scale,
        )
        for k, z, y, u in zip(
            ["impact", "bdot", "mid", "mid_rate", "amplitude", "amp_rate"],
            q,
            error,
            profile_err,
        ):
            row[k] = z
            row[k + "_err"] = y
            row[k + "_white"] = u
        if verbose:
            print(
                self.i,
                self.col,
                self.era,
                len(self.group),
                round(T, 1),
                round(deriv * q[1], 1),
                round(abs(deriv) * error[1], 1),
                [round(float(x), 5) for x in q],
                flush=True,
            )
        return row, q


if __name__ == "__main__":
    out = []
    for key in ["phot", "pixel"]:
        a = sample(key)
        for col in [1, 0]:
            for i in [2, 1]:
                for era, mode in [
                    (0, "fixed"),
                    (0, "drift"),
                    (0, "null"),
                    (1, "era"),
                    (2, "era"),
                    (3, "era"),
                ]:
                    t = Events(a, i, col, era)
                    row, _ = t.fit(
                        amptrend=mode in ["drift", "null"], flat=mode == "null"
                    )
                    out.append(dict(data=key, col=col, model=mode, **row))
                    write("chordmodel.csv", out)
