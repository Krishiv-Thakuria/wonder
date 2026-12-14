"""Evaluate exactly six predictions per sign in the pre-sector-70 archive."""

from rapidhost import base, stars, inputs, Path, np, light, evidence, write
from companions import product
import csv


def main():
    a = list(csv.DictReader(open(base / "rapid93.csv")))
    fs = (base / "ultra_files.txt").read_text().splitlines()
    rows = []
    for sign in [1, -1]:
        for r in [q for q in a if int(q["sign"]) == sign][:6]:
            k = r["tic"]
            files = [f for f in fs if int(f.split("-")[2]) == int(k)]
            _, masks, _, _ = inputs(next(x for x in stars if x.split()[0] == k))
            for f in files:
                if not Path(f).exists():
                    print(product(f), flush=True)
            if not files:
                continue
            data = np.hstack([light(f, masks) for f in files])
            p, e, d = [float(r[col]) for col in ("period", "epoch", "width")]
            n, pos, z, loc, sc = evidence(data, p, e, d)
            rows.append(
                dict(
                    **r,
                    sectors=len(files),
                    old_n=n,
                    old_pos=pos if sign == 1 else n - pos,
                    old_ppm=sign * z,
                    old_local=sign * loc,
                    old_scatter=sign * sc,
                )
            )
            print(
                "fixed",
                k,
                sign,
                n,
                round(z * sign, 2),
                round(sign * loc, 2),
                round(sign * sc, 2),
                flush=True,
            )
            write("ultra_old.csv", rows)


if __name__ == "__main__":
    main()
