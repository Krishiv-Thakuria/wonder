"""Retest all signals scoring at least two on the final sector using previous years."""

from earlier_test import inputs, Path, base, csv, test, np
from companions import product
from measure import write


def go():
    a = list(csv.DictReader(open(base / "companions93.csv")))
    rows = [r for r in a if float(r["held_score"]) >= 2]
    names = (base / "screenfiles.txt").read_text().splitlines()
    out = []
    for k in dict.fromkeys(r["tic"] for r in rows):
        files = sorted(f for f in names if int(f.split("-")[2]) == int(k))
        if not files:
            print("no files", k, flush=True)
            continue
        for f in files:
            if not Path(f).exists():
                print(product(f), flush=True)
        v, raw = inputs(k, files)
        for row in rows:
            if row["tic"] != k:
                continue
            p, e, d, sign = map(
                float, [row[t] for t in ["period", "epoch", "width", "sign"]]
            )
            n, pos, ppm, z = test(v, p, e, d, sign)
            print(
                "result",
                k,
                sign,
                round(p, 6),
                len(files),
                n,
                pos,
                round(ppm, 2),
                round(z, 2),
                flush=True,
            )
            out.append(
                dict(
                    **row,
                    sectors=len(files),
                    old_n=n,
                    old_pos=pos,
                    old_ppm=ppm,
                    old_z=z,
                )
            )
        write("held93.csv", out)


if __name__ == "__main__":
    go()
