"""Rank additional inner-orbit timing predictions on training quarters only."""

import time

from suncheck import parts, summarize
from sunrise import Path, blind, manifests, np, read, rows_for, series, stars, write


def match(p, others):
    for q in others:
        a = max(p / q, q / p)
        if abs(a - round(a)) < 0.0017 * a and a <= 12.1:
            return True
    return False


def select(k, a, masks):
    known = [float(r["p"]) for r in masks]
    rho = float(masks[0]["rho"])
    clock = blind(a, rho, known)
    out = []
    for s in [1, -1]:
        used = []
        for r in clock:
            p = r["p"]
            if s != r["sign"] or match(p, known + used):
                continue
            u, _ = parts(a, r, s)
            cut = summarize(u)
            out.append(dict(kic=k, **r, **cut))
            used.append(p)
            if len(used) == 4:
                break
    return out


def gather():
    sample = manifests()
    masks = stars()
    out = Path("suncache")
    out.mkdir(exist_ok=True)
    ready = []
    log = []
    for k, files in sorted(sample.items()):
        if len(files) < 8:
            continue
        path = out / (k + ".csv")
        start = time.monotonic()
        if not path.exists():
            a = series(rows_for(k, files, "train"), masks[k])
            rows = select(k, a, masks[k])
            assert len(rows)
            write(path, rows)
        rows = read(path)
        ready += rows
        fit = [
            max([float(v["z"]) for v in rows if int(v["sign"]) == s], default=0)
            for s in [1, -1]
        ]
        log.append(
            {
                "kic": k,
                "train": len(rows_for(k, files, "train")),
                "check": len(rows_for(k, files, "check")),
                "n": len(rows),
                "dip": fit[0],
                "rise": fit[1],
            }
        )
        print(
            len(log),
            k,
            len(rows),
            np.round(fit, 2),
            round(time.monotonic() - start, 2),
            flush=True,
        )
    write("sunpredict.csv", ready)
    write("sunfields.csv", log)


if __name__ == "__main__":
    gather()
