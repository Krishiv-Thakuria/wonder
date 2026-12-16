"""Find pairs of red dwarfs outside the earlier surveys and reserve the last two visits."""

from twinlist import table, base, Path, read, write
from compact109 import np, BytesIO, fits, requests, sys, time, hashlib
import re
from collections import defaultdict


def select():
    from tess_stars2px import tess_stars2px_function_entry as project

    obs = table("mrt")
    orbit = table("tbl2")
    size = table("tbl3")
    skip = {
        r["tic"]
        for f in ["emberpool", "twinlist", "pairlist"]
        for r in read(base / (f + ".csv"))
    } | {"199574208"}
    pool = {}
    for k, r in sorted(orbit.items()):
        if k in skip or k not in size or k not in obs:
            continue
        p, e, a, b, h, u, v, ec, te = map(float, r.split()[1:])
        m = obs[k]
        mag = float(m[61:68])
        if not (
            0.7 < p < 6
            and abs(h - 0.5) < 0.01
            and max(u, v) < 0.13 * p
            and min(a, b) > 0.01
            and m[102:107].strip() == "False"
            and mag < 13.5
        ):
            continue
        ra, rb, ma, mb = [float(size[k][i : i + 6]) for i in (18, 25, 60, 67)]
        if min(ra, rb, ma, mb) < 0.05:
            continue
        pool[k] = dict(
            tic=k,
            tmag=mag,
            lon=float(m[39:49]),
            lat=float(m[50:60]),
            p=p,
            e=e,
            phase=h,
            dep1=a,
            dep2=b,
            d1=u,
            d2=v,
            ra=ra,
            rb=rb,
            ma=ma,
            mb=mb,
        )
    params = [
        np.array([float(row[key]) for row in pool.values()])
        for key in ["tic", "lon", "lat"]
    ]
    params[0] = params[0].astype(int)
    ids, _, _, sects, cam, ccd, x, y, _ = project(*params)
    visits = defaultdict(list)
    for k, s, u, v in zip(ids, sects, x, y):
        if 27 <= s <= 109 and 49 < u < 2088 and 6 < v < 2043:
            visits[str(k)].append(int(s))
    plan = []
    for k in sorted(visits, key=lambda k: pool[k]["tmag"]):
        sectors = sorted(set(visits[k]))
        if len(sectors) < 4:
            continue
        plan.append(
            dict(
                **pool[k],
                train=" ".join(map(str, sectors[:-2])),
                test=" ".join(map(str, sectors[-2:])),
            )
        )
    write("doubletlist.csv", plan)
    print(
        len(pool), len(plan), sum(len(v["train"].split()) for v in plan), 2 * len(plan)
    )


def systems():
    f = Path("doubletlist.csv")
    return [
        {k: v if k in ("tic", "train", "test") else float(v) for k, v in r.items()}
        for r in read(f if f.exists() else base / f)
    ]


def filename(k, s):
    return f"hlsp_qlp_tess_ffi_s{s:04d}-{int(k):016d}_tess_v{2 if 74 <= s <= 79 else 1:02d}_llc.fits"


def unpack(b, k, s):
    with fits.open(BytesIO(b), memmap=False) as hd:
        h = hd[0].header
        assert int(h["SECTOR"]) == s and int(h["TICID"]) == int(k)
        a = hd[1].data
        t = a["TIME"].astype(float)
        corrected = next(v for v in ["DET_FLUX", "KSPSAP_FLUX"] if v in a.columns.names)
        y = np.column_stack([a[corrected], a["SAP_FLUX"]]).astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(y).all(1)
        t, y = t[ok], y[ok]
        assert (np.diff(t) > 0).all()
        if len(t):
            m = np.median(y, axis=0)
            if min(m) <= 0:
                return t[:0], y[:0], "invalid"
            y = (y / m - 1) * 1e6
        return t, y, corrected


def retrieve(k, s, session):
    name = filename(k, s)
    dest = Path("qlpcache") / (name + ".npz")
    tid = f"{int(k):016d}"
    loc = "/".join(tid[i : i + 4] for i in range(0, 16, 4))
    url = f"https://archive.stsci.edu/hlsps/qlp/s{s:04d}/{loc}/{name}"
    if not dest.exists():
        for attempt in range(4):
            try:
                time.sleep(2.0 + 10 * attempt)
                r = session.get(url, timeout=60)
                if r.status_code == 404 and attempt > 0:
                    return dict(
                        tic=k,
                        sector=s,
                        name=name,
                        n=0,
                        sha="",
                        product="absent",
                        url=url,
                    )
                r.raise_for_status()
                b = r.content
                assert b.startswith(b"SIMPLE") and len(b) < 15e6
                sha = hashlib.sha256(b).hexdigest()
                t, y, kind = unpack(b, k, s)
                tmp = dest.with_suffix(".tmp.npz")
                np.savez_compressed(tmp, t=t, y=y.astype("f4"), sha=sha, kind=kind)
                tmp.replace(dest)
                break
            except requests.RequestException as ex:
                if attempt == 3:
                    raise
                print("retry", k, s, str(ex)[:86], flush=True)
    with np.load(dest) as v:
        return dict(
            tic=k,
            sector=s,
            name=name,
            n=len(v["t"]),
            sha=str(v["sha"]),
            product=str(v["kind"]),
            url=url,
        )


def run(mode, count=0):
    assert mode in ("train", "test")
    if mode == "test":
        assert Path("doubletpred.csv").exists()
    Path("qlpcache").mkdir(exist_ok=True)
    rows = []
    with requests.Session() as session:
        for i, r in enumerate(systems()):
            if count and i >= count:
                break
            for s in r[mode].split():
                rows.append(retrieve(r["tic"], int(s), session))
            print(
                i + 1, r["tic"], len(rows), sum(int(v["n"]) for v in rows), flush=True
            )
            write("doublet" + mode + ".csv", rows)


if __name__ == "__main__":
    if sys.argv[1] == "plan":
        select()
    else:
        run(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 0)
