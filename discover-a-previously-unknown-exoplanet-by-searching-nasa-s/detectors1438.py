"""Common-clock transit check on comparable stars on the same detector."""

from motion import measure, loadfile, fits, np
from tpf1438 import names
from rv1438 import P, E
from measure import write
from companions import product
from pathlib import Path
from collections import defaultdict
import sys


def getlist():
    import glob

    files = []
    for ref in sorted(names()):
        ref = ref.replace("_tp", "_lc")
        a = fits.getheader(ref)
        for f in sorted(glob.glob("*-" + ref.split("-")[1] + "-*lc.fits")):
            b = fits.getheader(f)
            if (
                a["CAMERA"] != b["CAMERA"]
                or a["CCD"] != b["CCD"]
                or abs(b["TESSMAG"] - a["TESSMAG"]) > 1.5
            ):
                continue
            files.append(f)
    Path("detectors1438.txt").write_text("\n".join(files) + "\n")
    return files


def run():
    files = (
        getlist()
        if "--index" in sys.argv
        else Path(__file__).with_name("detectors1438.txt").read_text().splitlines()
    )
    group = defaultdict(list)
    for f in files:
        group[f.split("-")[1]].append(f)
    rows = []
    for group_names in group.values():
        ref = next(f for f in group_names if "0229650439-" in f)
        product(ref)
        h = fits.getheader(ref, 1)
        a = fits.getheader(ref)
        x = fits.getdata(ref, 1)
        # Convert to target barycentric clock using common cadence numbers.
        for f in group_names:
            product(f)
            s, y = loadfile(f)
            b = fits.getheader(f)
            j = fits.getdata(f, 1)
            good = np.isfinite(j["TIME"])
            ids = j["CADENCENO"][good][np.searchsorted(j["TIME"][good], y[:, 0])]
            m = np.isin(ids, x["CADENCENO"])
            y = y[m]
            y[:, 0] = x["TIME"][np.searchsorted(x["CADENCENO"], ids[m])]
            y = y[np.isfinite(y[:, 0])]
            for p, e in [(5.1396666, 3641.839847), (9.4280902, 3632.101735)]:
                y = y[abs((y[:, 0] - e + p / 2) % p - p / 2) > 0.1]
            events = measure(y, P, E, 0.07)
            for cycle, raw, corr, _, _ in events:
                rows.append(
                    dict(
                        tic=b["TICID"],
                        sector=s,
                        cycle=int(cycle),
                        raw=raw,
                        corrected=corr,
                    )
                )
    write("detectors1438.csv", rows)
    summarize(rows)


def summarize(rows):
    control = defaultdict(list)
    target = {}
    for r in rows:
        key = (r["sector"], r["cycle"])
        if int(r["tic"]) == 229650439:
            target[key] = float(r["corrected"])
        else:
            control[key].append(float(r["corrected"]))
    for n in [1, 2, 3]:
        a = np.array(
            [[target[k], np.median(control[k])] for k in target if len(control[k]) >= n]
        )
        if len(a) < 2:
            continue
        y = np.column_stack((a, a[:, 0] - a[:, 1]))
        print(
            n,
            len(y),
            np.round(y.mean(0), 2),
            np.round(y.std(0, ddof=1) / len(y) ** 0.5, 2),
        )
    print("stars", len(set(r["tic"] for r in rows)))


if __name__ == "__main__":
    run()
