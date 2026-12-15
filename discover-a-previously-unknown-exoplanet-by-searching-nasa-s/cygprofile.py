"""One time series per observing block, across both missions."""

import subprocess
from hashlib import sha256
from pathlib import Path

from astropy.io import fits

from beatlist import read, write
from planeshape import load, median_abs_deviation, median_filter, norm, np, sector, tick

durations = np.array([0.09, 0.12, 0.16, 0.212])
base = Path(__file__).parent


def sources(strict=False):
    kept = {}
    for row in read("cygfiles.csv"):
        path = Path(row["name"])
        assert sha256(path.read_bytes()).hexdigest() == row["sha"]
        q = int(row["quarter"])
        with fits.open(path, memmap=False) as h:
            a = h[1].data
            vals = [
                a[k].copy() for k in ("TIME", "SAP_FLUX", "PDCSAP_FLUX", "SAP_QUALITY")
            ]
        if q in kept:
            assert all(
                np.array_equal(x, y, equal_nan=True) for x, y in zip(vals, kept[q])
            )
            continue
        kept[q] = vals
    assert len(kept) == 16
    for q, (t, sap, pdc, flags) in kept.items():
        reject = 1130799
        if strict:
            reject |= 131072 + 262144
        good = (
            np.isfinite(t + sap + pdc) & ((flags & reject) == 0) & (sap > 0) & (pdc > 0)
        )
        y = np.column_stack([pdc[good], sap[good]]).astype(float)
        if len(y) < 150:
            continue
        y = 1.0e6 * (y / np.median(y, axis=0) - 1.0)
        yield "K", q, t[good] - 2167.0, y
    for row in read("cygtess.csv"):
        f = row["file"]
        t, y = load(f)
        yield "T", sector(f), t, y


def profiles(strict=False, add=None):
    table = []
    info = []
    for mission, b, t, y in sources(strict):
        assert np.all(np.diff(t) > 0)
        finite = len(t)
        if add is not None:
            p, e, d, depth = add
            u = (t - e + p / 2) % p - p / 2
            times = np.linspace(-0.5, 0.5, 21) * (
                0.020434 if mission == "K" else 1 / 720
            )
            template = np.clip(
                (0.5 - abs(u[:, None] + times) / d) / 0.18, 0.0, 1.0
            ).mean(1)
            y = y - depth * template[:, None]
        diff = y - median_filter(y, size=(11, 1), mode="nearest")
        good = (
            abs(diff) < 10 * median_abs_deviation(diff, axis=0, scale="normal")
        ).all(1)
        t, y = t[good], y[good]
        pix = np.arange(int(np.ceil(t[0] / tick)), int(np.floor(t[-1] / tick)) + 1)
        body = f"{len(t)} 4 {len(pix)}|".encode()
        for x in (np.column_stack((t, y)), durations, pix * tick):
            body += np.asarray(x, "f8").tobytes()
        code = "./cygshape" if mission == "K" else "./planeshape"
        f = np.frombuffer(subprocess.check_output([code], input=body), "f8").reshape(
            4, len(pix), 6
        )
        z = norm(f)
        info.append(
            dict(
                mission=mission,
                block=b,
                finite=finite,
                n=len(t),
                start=t.min(),
                end=t.max(),
                valid=sum(f[2, :, 4] > 0),
                scatter_pdc=median_abs_deviation(
                    f[2, f[2, :, 4] > 0, 0], scale="normal"
                )
                if np.any(f[2, :, 4] > 0)
                else "",
            )
        )
        table.append(
            (
                mission,
                b,
                pix[0],
                z.transpose(1, 0, 2).copy(),
                f.transpose(1, 0, 2).copy(),
            )
        )
    return table, info


def clocks():
    v = [(float(r["period"]), float(r["bjd"]) - 2457000) for r in read("cygtime.csv")]
    v.extend((float(r["period"]), float(r["epoch"])) for r in read("cygbank.csv"))
    return np.array(v) / tick


def evaluate(table, waves, delta):
    k = sum(v[0] == "K" for v in table)
    assert all(v[0] == "K" for v in table[:k])
    parts = [
        f"{len(waves)} {len(delta)} {len(table)} {k}|".encode(),
        waves.astype("f8").tobytes(),
        delta.astype("f8").tobytes(),
    ]
    for _, _, start, z, f in table:
        parts += [
            np.array([start, len(z)], "i4").tobytes(),
            z[:, :, :2].astype("f4").tobytes(),
        ]
    ans = subprocess.check_output(["./cygfold"], input=b"".join(parts))
    return np.frombuffer(ans, "f8").reshape(len(delta), 2, 3)


def randoms(n, blocks):
    return np.vstack(
        (np.zeros((1, blocks)), np.random.default_rng(186408).uniform(size=(n, blocks)))
    )


def main():
    table, info = profiles()
    write("cygprofile.csv", info)
    for label in ("K", "T"):
        x = [r for r in info if r["mission"] == label]
        print(label, len(x), sum(r["n"] for r in x), flush=True)
    bank = clocks()
    delta = randoms(8192, len(info))
    ans = []
    for j in range(0, len(delta), 512):
        vals = evaluate(table, bank, delta[j : j + 512])
        assert (vals[:, :, 1] >= 0).all()
        ans.extend(vals)
        print(j, vals[0].round(5), flush=True)
    ans = np.array(ans)
    rows = [
        dict(
            draw=i,
            dip=a[0],
            dip_index=int(a[1]),
            dip_w=int(a[2]),
            rise=b[0],
            rise_index=int(b[1]),
            rise_w=int(b[2]),
        )
        for i, (a, b) in enumerate(ans)
    ]
    write("cygrandom.csv", rows)
    print(
        "scores",
        ans[0, :, 0],
        "ge",
        [(ans[1:, :, 0].max(1) >= s - 1.0e-8).sum() for s in ans[0, :, 0]],
    )


if __name__ == "__main__":
    main()
