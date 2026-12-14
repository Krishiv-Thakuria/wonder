"""Fixed phase velocity check on the published TOI-1438 HARPS-N and HIRES spectra."""

import html, re, requests
import numpy as np
from pathlib import Path

P, E = 2.461784155168962, 1684.06921991669
url = "https://arxiv.org/html/2508.21533v1"


def load():
    path = Path("arxiv.html")
    if not path.exists():
        r = requests.get(url, timeout=200)
        r.raise_for_status()
        path.write_bytes(r.content)
    tables = re.findall(r"<table\b.*?</table>", path.read_text(), re.S)

    def rows(idx):
        out = []
        for i in idx:
            for row in re.findall(r"<tr\b.*?</tr>", tables[i], re.S):
                s = " ".join(
                    html.unescape(re.sub("<[^>]+>", " ", row)).split()
                ).replace("−", "-")
                if not re.match(r"^[0-9]{4}", s):
                    continue
                t, y, err = map(float, s.split()[:3])
                if t > 2400000:
                    t -= 2457000
                out.append((t, y, err))
        a = np.array(out)
        assert np.all((a[:, 0] > 1800) & (a[:, 0] < 3900))
        return a

    return rows([6, 7]), rows([8, 9]), rows([10])


def signal(t, p=P, e=E):
    return -np.sin(2 * np.pi * (t - e) / p)


def fit(a, mode, jitter=2.0, p=P, e=E):
    t, y, s = a.T
    s = np.hypot(s, jitter)
    cols = [signal(t, 5.1396666, 3641.839847), signal(t, 9.4280902, 3632.101735)]
    if mode == "free":
        for per in [5.1396666, 9.4280902]:
            cols.extend([np.sin(2 * np.pi * t / per), np.cos(2 * np.pi * t / per)])
        cols = cols[2:]
    if mode == "poly":
        cols.extend([((t - t.mean()) / 365) ** i for i in range(6)])
    else:
        gap = {"season": 70, "free": 70, "local": 12, "month": 31}[mode]
        label = np.cumsum(np.r_[0, np.diff(t) > gap])
        for j in np.unique(label):
            m = label == j
            cols.append(m.astype(float))
            if np.ptp(t[m]) > 5:
                cols.append((t - t[m].mean()) * m)
    X = np.column_stack(cols) / s[:, None]
    Z = np.column_stack([y / s, signal(t, p, e) / s])
    v, z = (Z - X @ np.linalg.lstsq(X, Z, rcond=None)[0]).T
    dof = max(1, len(y) - np.linalg.matrix_rank(X) - 1)
    k = (v @ z) / (z @ z)
    residual = v - k * z
    err = np.sqrt((residual @ residual) / dof / (z @ z))
    return np.array([k, err, k / err, dof])


if __name__ == "__main__":
    for label, a in zip(["DRS", "alternative", "HIRES"], load()):
        a = a[np.argsort(a[:, 0])]
        print(label, len(a), len(np.unique(np.floor(a[:, 0]))), a[0, 0], a[-1, 0])
        for mode in ["season", "free", "month", "local", "poly"]:
            r = fit(a, mode)
            print(mode, r.round(3))
