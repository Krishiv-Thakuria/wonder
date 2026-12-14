"""Test for wavelength variation by differencing groups of spectral orders."""

from pathlib import Path
import csv, json, requests
from carm_search import np, fit, trig, data


def orders():
    path = Path("testorders.csv")
    if not path.exists():
        q = "SELECT bjd,rv_orders_serval,err_rv_orders_serval FROM carmenes.rvs WHERE object='J02015+637' order by bjd"
        r = requests.get(
            "https://dc.zah.uni-heidelberg.de/tap/sync",
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
            timeout=80,
        )
        r.raise_for_status()
        path.write_bytes(r.content)
    rows = list(csv.DictReader(path.open()))
    return np.array([float(r["bjd"]) for r in rows]), np.array(
        [[json.loads(r[k].replace("None", "null")) for k in list(r)[1:]] for r in rows],
        float,
    )


def compare():
    a = dict(data())["J02015+637"]
    t, y, s = a[:, :3].T
    tt, b = orders()
    assert np.allclose(t, tt, rtol=0, atol=1e-6)
    use = np.all(np.isfinite(b[:, 0]) & (b[:, 1] > 0), axis=0)
    print("orders", np.where(use)[0][[0, -1]])
    vals = b[:, 0, use]
    vals -= np.median(vals, axis=0)
    x = t - t[0]
    mat = np.column_stack(
        (
            np.ones(len(t)),
            x / 365,
            trig(x, 1 / 24.489620414),
            trig(x, 1 / 105.279947936),
        )
    )
    s = np.hypot(s, np.median(s[:36]))
    ref = fit(mat[:36], y[:36], s[:36])[-2:]

    def estimate(z):
        def part(i):
            return fit(mat[i], z[i], s[i])[-2:]

        theta = part(np.arange(len(t)))
        jack = np.array([part(np.delete(np.arange(len(t)), i)) for i in range(len(t))])
        return np.array(
            [
                np.linalg.norm(theta),
                theta @ ref / np.linalg.norm(ref),
                np.std(jack @ ref / np.linalg.norm(ref)) * np.sqrt(len(t) - 1),
            ]
        )

    for key, z in [
        ("corrected", y),
        ("uncorrected", a[:, 3]),
        ("correction", y - a[:, 3]),
        ("ccf times 1000", a[:, 5] * 1000),
    ]:
        print(key, estimate(z).round(3))
    for how in ["median", "weighted"]:
        groups = []
        for sl in np.array_split(np.arange(vals.shape[1]), 3):
            z = vals[:, sl]
            weights = b[:, 1, use][:, sl] ** -2
            weights[abs(z - np.median(z, axis=1)[:, None]) > 5 / np.sqrt(weights)] = 0
            groups.append(
                np.median(z, axis=1)
                if how == "median"
                else np.sum(z * weights, axis=1) / weights.sum(1)
            )
        for j, k in [(0, 2), (0, 1), (1, 2)]:
            print(how, j, k, estimate(groups[j] - groups[k]).round(3))


if __name__ == "__main__":
    compare()
