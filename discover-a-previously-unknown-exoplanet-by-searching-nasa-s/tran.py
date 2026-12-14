"""Check a frozen 22.956 d transit prediction against velocities from Tran et al. 2022."""

from pathlib import Path
import tarfile, requests, numpy as np, csv

base = Path(__file__).parent


def data():
    path = Path("tran.tar.gz")
    if not path.exists():
        r = requests.get("https://arxiv.org/src/2203.04334", timeout=240)
        r.raise_for_status()
        path.write_bytes(r.content)
    with tarfile.open(path) as f:
        tex = f.extractfile("toi-1670.tex").read().decode()
    out = []
    for line in tex.splitlines():
        if not line.strip().startswith("245") or line.count("&") < 4:
            continue
        t, y, s, ins = [u.strip().replace("$", "") for u in line.split("&")[:4]]
        j = ["Tull", "FIES", "HARPS-N"].index(ins.split()[0])
        out.append(
            [float(t) - 2457000, float(y), np.hypot(float(s), [22.5, 5.3, 4.3][j]), j]
        )
    assert len(out) == 65
    return np.array(out)


def basis(t, mode):
    x = [t * 0 + 1]
    for p, e in [
        (40.7501028, 3503.136603),
        (10.9836724, 3468.361028),
        (123.050751025, 1822.920646),
    ]:
        phi = 2 * np.pi * (t - e) / p
        x.append(-np.sin(phi))
        if mode >= 1:
            x.append(np.cos(phi))
        if mode == 2 and p < 50:
            x.extend([np.sin(2 * phi), np.cos(2 * phi)])
    return x


def run(a, mode, trial):
    t, y, s, j = a.T
    X = np.column_stack(
        [
            j == 1,
            j == 2,
            *basis(t, mode),
            -np.sin(2 * np.pi * (t - trial[0]) / trial[1]),
        ]
    )
    b = np.linalg.lstsq(X / s[:, None], y / s, rcond=None)[0]
    cov = np.linalg.inv((X / s[:, None]).T @ (X / s[:, None]))
    resid = (y - X @ b) / s
    return b[-1], np.sqrt(cov[-1, -1]), sum(resid**2) / (len(y) - len(b)), b[3]


if __name__ == "__main__":
    a = data()
    r = next(
        r
        for r in csv.DictReader(open(base / "companions10.csv"))
        if r["tic"] == "441739020"
    )
    trial = float(r["epoch"]), float(r["period"])
    for mode in (0, 1, 2):
        print(
            "model, K, error, reduced chi-square, Kc",
            mode,
            np.round(run(a, mode, trial), 3),
        )
        delete = [run(np.delete(a, i, axis=0), mode, trial)[0] for i in range(len(a))]
        print("leave-one range", np.round([min(delete), max(delete)], 3))
