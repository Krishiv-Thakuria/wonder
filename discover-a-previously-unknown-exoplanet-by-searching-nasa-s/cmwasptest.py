"""Measure only the camera windows fixed by the SuperWASP timing audit."""

from cmwasp import (
    observations,
    hashes,
    test_windows,
    fits,
    depth,
    write,
    usable,
    np,
    ep,
    pb,
)
from cmwindow import source


def estimate(x, signal, f, err, order):
    scale = np.median(f[signal < 10])
    assert scale > 0
    y = (f / scale - 1) * 1e6
    sigma = err * 1e6 / scale
    assert np.all(np.isfinite(y + sigma)) and np.min(sigma) > 0
    # Fit shape and baseline together, positive coefficient means dimming.
    D = np.column_stack([x**i for i in range(order + 1)] + [-signal])
    w = 1 / sigma**2
    for i in range(6):
        A = np.linalg.solve(D.T @ (D * w[:, None]), D.T * w)
        res = y - D @ (A @ y)
        mad = max(1.0, 1.4826 * np.median(abs(res - np.median(res))))
        if i < 5:
            w = np.minimum(1, 2.5 * mad / np.maximum(1.0, abs(res))) / sigma**2
    a = A[-1] @ y
    line = A[-1]
    formal = np.linalg.norm(line * sigma)
    white = mad * np.linalg.norm(line)
    blocks = []
    for dt in (10, 20):
        for shift in (0.0, 0.5):
            ii = np.floor((x - x.min()) * 1440 / dt + shift).astype(int)
            blocks.append(np.linalg.norm(np.bincount(ii, weights=res * line)))
    se = max(formal, white, *blocks)
    # Weighted loss gain, refitting the baseline with fixed robust weights.
    v = (
        D[:, -1]
        - D[:, :-1]
        @ np.linalg.lstsq(
            D[:, :-1] * np.sqrt(w[:, None]), D[:, -1] * np.sqrt(w), rcond=None
        )[0]
    )
    gain = (2 * a - 1) * np.sum(w * v**2)
    return dict(
        a=a, se=se, formal=formal, white=white, block=max(blocks), gain=gain, mad=mad
    )


def test():
    audit = source("cmwasptimes.csv")
    stars = []
    rows = []
    totals = []
    for k in hashes:
        t, ids, cam, ok, y = observations(k, True)
        for j, col in [(0, "raw"), (2, "tam")]:
            inside = ok & (abs((t - ep + pb / 2) % pb - pb / 2) < 0.007)
            f = y[:, j]
            outer = f[ok & usable(t)]
            eclipse = 1 - np.median(f[inside]) / np.median(outer)
            stars.append(
                dict(
                    k=k,
                    col=col,
                    n=inside.sum(),
                    eclipse=eclipse,
                    madppm=1.4826e6 * np.median(abs(outer / np.median(outer) - 1)),
                )
            )
            print(stars[-1], flush=True)
        for name, r in fits():
            z = depth(t, r, h=0.025).sum(0)
            masks = [(m, q) for m, q in test_windows(t, cam, ok, z) if m["qualifies"]]
            frozen = [
                m
                for m in audit
                if m["k"] == k and m["model"] == name and int(m["qualifies"])
            ]
            assert [int(m["core"]) for m in frozen] == [m["core"] for m, q in masks]
            assert np.allclose(
                [float(m["center"]) for m in frozen],
                [m["center"] for m, q in masks],
                rtol=0,
                atol=1e-7,
            )
            if not masks:
                continue
            for j, col in [(0, "raw"), (2, "tam")]:
                for order in (1, 2):
                    key = dict(k=k, model=name, col=col, order=order)
                    keep = []
                    for meta, q in masks:
                        d = estimate(
                            t[q] - meta["center"], z[q], y[q, j], y[q, j + 1], order
                        )
                        keep.append(d)
                        rows.append(dict(**key, **meta, **d))
                    a = np.array([b["a"] for b in keep])
                    wt = np.array([b["se"] ** -2 for b in keep])
                    mean = wt @ a / wt.sum()
                    err = wt.sum() ** -0.5
                    gain = sum(m["gain"] for m in keep)
                    passes = (
                        min(b["eclipse"] for b in stars[-2:]) > 0.1
                        and mean > 4 * err
                        and (a > 0).sum() >= 2
                        and gain > 0
                    )
                    record = dict(
                        **key,
                        n=len(keep),
                        positive=(a > 0).sum(),
                        a=mean,
                        se=err,
                        z=mean / err,
                        gain=gain,
                        ok=int(passes),
                    )
                    totals.append(record)
                    if name == "original" or passes:
                        print(record, flush=True)
    write("cmwaspid.csv", stars)
    write("cmwaspdepth.csv", rows)
    write("cmwaspfit.csv", totals)


if __name__ == "__main__":
    test()
