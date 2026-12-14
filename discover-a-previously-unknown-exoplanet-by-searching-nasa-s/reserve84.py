"""Prospective cross-date evaluation. Produce the list before opening any new QLP dates."""

from sector84 import targets, Path, csv, write
from extended import inputs
from extras54 import get, requests
from broad6257 import spline, np
from exchange6257 import test
from astropy.io import fits
from scipy.ndimage import median_filter
from scipy.stats import median_abs_deviation
import sys

base = Path(__file__).parent
prior = {"278683844", "237204346", "317597583", "236817690", "229650439", "293954617"}
masks = {r.split()[0]: inputs(r)[1] for r, fs in targets()}


def manifest():
    sectors = list(csv.DictReader(open("sector84.csv")))
    assert len(sectors) == 84
    valid = {
        r["tic"]: r["extra"]
        for r in sectors
        if r["tic"] not in prior and int(r["extra_n"]) >= 4
    }
    out = []
    for file in ["broadgrid.csv", "grid54.csv"]:
        for v in csv.DictReader((base / file).open()):
            k = v["tic"]
            if k in valid and int(v["rank"]) <= 6:
                out.append(dict(**v, extra=valid[k]))
    assert len(out) == 12 * len(valid)
    write("reserve84.csv", out)
    print(len(valid), len(out), sum(len(v.split()) for v in valid.values()))


def predictions():
    return list(csv.DictReader((base / "reserve84.csv").open()))


def retrieve():
    files = {}
    for r in predictions():
        files[r["tic"]] = r["extra"]
    entries = []
    for k, nums in files.items():
        for s in map(int, nums.split()):
            try:
                f = get(int(k), s)
                result = "retrieved"
            except requests.RequestException as ex:
                result = (
                    str(ex.response.status_code) if ex.response is not None else "retry"
                )
                f = ""
            print(k, s, result, flush=True)
            entries.append(dict(tic=k, sector=s, result=result, file=f))
            write("archive84.csv", entries)


def extract(k, s, f):
    with fits.open(f) as h:
        a = h[1].data
        assert h[0].header["SECTOR"] == s
        col = "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX"
        y = np.column_stack([a[q].astype(float) for q in [col, "SAP_FLUX"]])
        t = a["TIME"].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(y).all(1)
        t, y = t[ok], y[ok]
    if len(t) < 60:
        raise ValueError("sparse")
    dt = np.median(np.diff(t))
    if not 0.0005 < dt < 0.04:
        raise ValueError("cadence")
    y = 1.0e6 * (y / np.median(y, axis=0) - 1)
    z = y - median_filter(y, size=(2 * int(0.23 / dt) + 1, 1), mode="nearest")
    good = (abs(z) < 8 * median_abs_deviation(z, axis=0, scale="normal")).all(1)
    for per, ep, h in masks[k]:
        good &= abs((t - ep + per / 2) % per - per / 2) > max(0.1, h / 24)
    if sum(good) < 60:
        raise ValueError("too few after masking")
    return [spline(t[good], y[good, q], dt).T for q in [0, 1]]


def counts(r, data):
    # Require at least one central bin in both products in the same cycle.
    p, e, h = [float(r[key]) for key in ("period", "epoch", "width")]
    ids = set()
    n = 0
    for a, b in data:

        def cycles(t):
            idx = abs((t - e + p / 2) % p - p / 2) < h / 2
            return set(np.rint((t[idx] - e) / p).astype(int))

        common = cycles(a[0]) & cycles(b[0])
        n += bool(common)
        ids.update(common)
    return n, len(ids)


def evaluate():
    rows = predictions()
    cache = list(csv.DictReader(open("archive84.csv")))
    allresults = []
    trials = 4096
    maxima = np.full((2, trials), -np.inf)
    for k in sorted(set(r["tic"] for r in rows)):
        sub = [r for r in rows if r["tic"] == k]
        data = []
        offsets = []
        for r in cache:
            if r["tic"] != k or r["result"] != "retrieved":
                continue
            s = int(r["sector"])
            assert str(s) in sub[0]["extra"].split()
            try:
                arr = extract(k, s, r["file"])
            except (ValueError, KeyError, AssertionError) as ex:
                print("excluded", k, s, str(ex)[:100], flush=True)
                continue
            data.append(arr)
            rng = np.random.default_rng(310284 + s)
            offsets.append(np.r_[0.0, rng.uniform(0, np.ptp(arr[0][0]), trials)])
        if len(data) < 3:
            print("insufficient", k, len(data), flush=True)
            continue
        scores = [test(sub, [v[q] for v in data], np.array(offsets))[0] for q in [0, 1]]
        weak = np.minimum(*scores)
        gaps = []
        for j in range(len(data)):
            loo = [
                test(
                    sub,
                    [v[q] for i, v in enumerate(data) if i != j],
                    np.zeros((len(data) - 1, 1)),
                )[0][:, 0]
                for q in [0, 1]
            ]
            gaps.append(np.minimum(*loo))
        drop = np.min(gaps, axis=0)
        for i, r in enumerate(sub):
            idx = int(r["sign"] == "-1")
            maxima[idx] = np.maximum(maxima[idx], weak[i, 1:])
            n, cyc = counts(r, data)
            allresults.append(
                dict(
                    **r,
                    used=len(data),
                    in_sectors=n,
                    cycles=cyc,
                    corr=scores[0][i, 0],
                    raw=scores[1][i, 0],
                    weak=weak[i, 0],
                    drop_sector=drop[i],
                    individual=sum(weak[i, 1:] >= weak[i, 0]),
                )
            )
        print(k, len(data), weak[:, 0].max(), flush=True)
    allresults.sort(key=lambda r: -r["weak"])
    for v in allresults:
        v["joint"] = sum(np.max(maxima, axis=0) >= v["weak"])
        v["passes"] = int(
            v["cycles"] >= 6
            and v["in_sectors"] >= 3
            and v["weak"] >= 3
            and v["drop_sector"] >= 2
            and (1 + v["joint"]) / (trials + 1) <= 0.05
        )
    write("outcome84.csv", allresults)
    write(
        "reference84.csv",
        [dict(rep=i + 1, dip=x, rise=y) for i, (x, y) in enumerate(maxima.T)],
    )
    print("assessed", len(allresults), "passes", sum(r["passes"] for r in allresults))


if __name__ == "__main__":
    {"freeze": manifest, "fetch": retrieve, "evaluate": evaluate}[sys.argv[1]]()
