"""Fixed simultaneous field checks on new apertures close to CM Dra."""

from cmcontrol import (
    samples,
    source,
    np,
    ep,
    pb,
    profile,
    extract,
    Path,
    sys,
    write,
    requests,
    time,
    hashlib,
    fits,
    BytesIO,
    re,
)
from collections import defaultdict

cache2 = Path("closecm")


def retrieve(row):
    name = row["name"]
    assert re.fullmatch("tess[0-9]+-s[0-9]{4}-[0-9]{16}-[0-9]+-s_lc[.]fits", name)
    out = cache2 / (name + ".npz")
    if not out.exists():
        sec, k = name.split("-")[1:3]
        dirs = "/".join(k[j : j + 4] for j in range(0, 16, 4))
        u = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/{sec}/{dirs}/{name}"
        for delay in [6, 15, 35, 65]:
            try:
                time.sleep(delay)
                r = requests.get(u, timeout=120)
                r.raise_for_status()
                break
            except requests.RequestException:
                if delay >= 65:
                    raise
        with fits.open(BytesIO(r.content), memmap=False) as h:
            for field, key in [
                ("TICID", "tic"),
                ("SECTOR", "sector"),
                ("CAMERA", "cam"),
                ("CCD", "ccd"),
            ]:
                assert int(row[key]) == h[0].header[field]
            a = h[1].data
            good = (
                (a["QUALITY"] == 0)
                & np.isfinite(a["TIME"])
                & np.isfinite(a["SAP_FLUX"])
            )
            ids = a["CADENCENO"][good]
            flux = a["SAP_FLUX"][good]
            tmp = out.with_suffix(".part")
            with tmp.open("wb") as stream:
                np.savez_compressed(
                    stream,
                    sha=hashlib.sha256(r.content).hexdigest(),
                    ids=ids,
                    flux=flux,
                )
            tmp.replace(out)
    with np.load(out) as h:
        return h["ids"], h["flux"].astype(float), str(h["sha"])


def download():
    cache2.mkdir(exist_ok=True)
    out = []
    for j, v in enumerate(source("cmcloserlist.csv")):
        ids, y, sha = retrieve(v)
        out.append(dict(**v, sha=sha, n=len(ids)))
        print(j + 1, v["tic"], v["sector"], len(ids), flush=True)
    write("cmclosefiles.csv", out)


def target(s):
    from cmcontrol import file

    row = next(r for r in source("cmdra_files.csv") if int(r["sector"]) == s)
    if "--local" in sys.argv:
        with fits.open(row["name"].replace("s_lc", "s_tp")) as h:
            a = h[1].data
            valid = np.isfinite(a["TIME"])
            t, _, _ = samples(s, [])
            u = a["TIME"][valid]
            ix = np.searchsorted(u, t).clip(1, len(u) - 1)
            ix -= np.asarray(abs(u[ix - 1] - t) < abs(u[ix] - t), int)
            assert max(abs(u[ix] - t)) < 1.0e-5
            return t, a["CADENCENO"][valid][ix]
    with file(row) as h:
        a = h[1].data
        ok = (
            (a["QUALITY"] == 0)
            & np.isfinite(a["TIME"])
            & np.isfinite(a["SAP_FLUX"])
            & np.isfinite(a["PDCSAP_FLUX"])
        )
        return a["TIME"][ok].astype(float), a["CADENCENO"][ok]


def measure():
    files = source("cmclosefiles.csv")
    model = source("cmshape.csv")[0]
    events = source("cmcontrol.csv")
    out = []
    for s in sorted({int(f["sector"]) for f in files}):
        t, ids = target(s)
        series = []
        for f in files:
            if int(f["sector"]) != s:
                continue
            v, y, h = retrieve(f)
            assert h == f["sha"]
            if len(y) < 500:
                continue
            _, i, j = np.intersect1d(ids, v, return_indices=True)
            z = np.full(len(t), np.nan)
            z[i] = (y[j] / np.median(y) - 1) * 1e6
            series.append((f["tic"], z))
        for a in events:
            if int(a["sector"]) != s or a["column"] != "sap":
                continue
            u = float(a["peak"])
            cycle = np.rint((t - u) / pb).astype(int)
            keep = (abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.047) & (
                abs(t - u - cycle * pb) < 130 / 1440
            )
            pc = cycle[keep]
            x = t[keep] - pc * pb
            z = profile(x, 2.0, model)
            for dt in np.unique(pc):
                m = pc == dt
                for tic, y in series:
                    r = extract((x[m] - u) * 1440, y[keep][m], z[m])
                    if r is None:
                        continue
                    out.append(
                        dict(
                            tic=tic,
                            sector=s,
                            star=a["star"],
                            shift=dt,
                            depth=r[0],
                            noise=r[2],
                            n=r[3].sum(),
                        )
                    )
    write("cmclosescores.csv", out)


def review():
    rows = source("cmclosescores.csv")
    events = source("cmcontrol.csv")
    rng = np.random.default_rng(8642007)
    groups = defaultdict(dict)
    for r in rows:
        groups[int(r["sector"]), r["star"], r["tic"]][int(r["shift"])] = float(
            r["depth"]
        )
    report = []
    totals = defaultdict(list)
    fields = []
    for s in sorted({k[0] for k in groups}):
        keys = [
            k
            for k in sorted(groups)
            if k[0] == s and 0 in groups[k] and len(groups[k]) >= 6
        ]
        if not keys:
            continue
        shared = sorted(set.intersection(*(set(groups[k]) for k in keys)))
        if len(shared) < 5 or any(sum(k[1] == j for k in keys) < 3 for j in ["1", "2"]):
            print("insufficient coverage", s, len(shared))
            continue
        index = np.r_[shared.index(0), rng.integers(len(shared), size=65536)]
        for star in ["1", "2"]:
            block = []
            for k in keys:
                if k[1] != star:
                    continue
                z = np.array([groups[k][dt] for dt in shared])
                block.append(z[index])
                totals[k[2]].append(z[index] == max(groups[k].values()))
            med = np.median(block, axis=0)
            fields.append(med)
            event = next(
                v
                for v in events
                if int(v["sector"]) == s and v["column"] == "sap" and v["star"] == star
            )
            report.append(
                dict(
                    sector=s,
                    star=star,
                    n=len(block),
                    shifts=len(shared),
                    cm=float(event["main"]),
                    other=med[0],
                    near_rank=1 + sum(z[0] > float(event["main"]) for z in block),
                    net=float(event["main"]) - med[0],
                    tail=np.mean(med >= med[0]),
                )
            )
    assert len(report) >= 20
    counts = np.sort([np.sum(g, axis=0) for g in totals.values()], axis=0)
    stats = []
    for name, x in [
        ("field_mean", np.mean(fields, axis=0)),
        ("deepest_total", np.sum(counts, axis=0)),
        ("second_count", counts[-2]),
    ]:
        tail = np.mean(x >= x[0])
        rec = dict(
            test=name,
            observed=x[0],
            average=np.mean(x[1:]),
            cut=np.quantile(x[1:], 1 - 0.05 / 3),
            tail=tail,
            flag=int(tail <= 0.05 / 3),
        )
        stats.append(rec)
        print(rec)
    print(
        len(report),
        sum(r["net"] > 0 for r in report),
        np.median([r["net"] for r in report]),
    )
    write("cmcloseevents.csv", report)
    write("cmcloseresults.csv", stats)
    write(
        "cmcloseranks.csv",
        [
            dict(
                tic=k,
                events=len(v),
                top=np.array(v)[:, 0].sum(),
                expected=np.sum(v, axis=0)[1:].mean(),
            )
            for k, v in totals.items()
        ],
    )


if __name__ == "__main__":
    if "--review" not in sys.argv:
        download()
        measure()
    review()
