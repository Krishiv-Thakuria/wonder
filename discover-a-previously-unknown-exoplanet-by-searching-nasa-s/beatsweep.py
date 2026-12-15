"""Find the best Kepler dip and brightening per resonance interval."""

import subprocess, sys
from pathlib import Path
from beatlist import read, write
from beatprofile import profiles, mapped, extract, durations, modulations, centers, np


def scan_one(kic, offsets=modulations, provided=None, *, bands=None):
    if bands is None:
        bands = [b for b in read("beatscan.csv") if b["kic"] == kic]
    prof, cycle, phase = profiles(kic, "train") if provided is None else provided
    buf = bytearray(f"{len(centers)} {len(durations)}|".encode())
    buf.extend(prof.tobytes())
    keys = []
    for k, d in enumerate(durations):
        inc = max(1, int(d * 25))
        for mode in offsets:
            buf.extend(f"\n{k} {inc} {d} {len(bands)}|".encode())
            buf.extend(mapped(d, mode, cycle, phase).astype("i4").tobytes())
            for j, band in enumerate(bands):
                buf.extend(f"\n{band['lo']} {band['hi']}\n".encode())
                for sign in (1, -1):
                    keys.append((k, mode, j, sign))
    out = subprocess.run(["./beatgrid"], input=buf, capture_output=True, check=True)
    best = {}
    for key, line in zip(keys, out.stdout.splitlines(), strict=True):
        k, mode, j, sign = key
        score, p, t, n = map(float, line.split())
        if not n:
            continue
        if (j, sign) not in best or best[j, sign]["score"] < score:
            v = bands[j]
            best[j, sign] = dict(
                kic=kic,
                sign=sign,
                band=j,
                which=v["which"],
                j=v["j"],
                side=v["side"],
                period=p,
                epoch=t,
                width=durations[k],
                mode=mode,
                n=int(n),
                score=score,
            )
    final = []
    for sign in (1, -1):
        rows = sorted(
            [r for r in best.values() if r["sign"] == sign], key=lambda r: -r["score"]
        )
        for rank, r in enumerate(rows, 1):
            k = durations.index(r["width"])
            t, q, z = extract(prof, k, r, cycle, phase)
            s = z.sum(axis=0) / np.sqrt(len(t))
            assert len(t) == r["n"] and np.isclose(min(s), r["score"], atol=1e-7), (
                kic,
                r,
                len(t),
                s,
            )
            final.append(
                dict(
                    **r,
                    rank=rank,
                    quarters=len(np.unique(q)),
                    both=int(np.sum(z.min(axis=1) > 0)),
                    pdc=s[0],
                    sap=s[1],
                )
            )
    return final


def main():
    if len(sys.argv) > 1:
        print(scan_one(sys.argv[1])[:1])
        return
    files = read("beatfiles_train.csv")
    pool = Path("beatpool")
    pool.mkdir(exist_ok=True)
    rows = []
    for v in read("beatstars.csv"):
        kic = v["kic"]
        assert sum(r["kic"] == kic for r in files) >= 3
        f = pool / f"{kic}.csv"
        if not f.exists():
            r = scan_one(kic)
            if r:
                write(f, r)
            else:
                f.write_text("")
        r = read(f)
        print(kic, len(r), r[0]["score"] if r else "-")
        rows.extend(r)
    write("beatpeaks.csv", rows)
    write("beatpred.csv", [r for r in rows if int(r["rank"]) <= 3])


if __name__ == "__main__":
    main()
