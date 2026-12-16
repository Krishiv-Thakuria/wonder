"""SuperWASP DR1 timing and camera coverage for the CM Dra field."""

from cmhistory import (
    get_body_barycentric,
    SkyCoord,
    Time,
    c,
    u,
    np,
    e,
    p,
    pb,
    ep,
    write,
    depth,
    fits,
    usable,
)
from pathlib import Path
from collections import Counter
import requests, hashlib, time

hashes = {
    "163420.45+570938.4": "2f56c7deea7b3a2bbd49ebbc6458be92c6bcd244a4ff4c248d7a506e41dc147c",
    "163421.17+570937.6": "6f9b7bd79a291ed90dd49ba0052301cc0d84a8c01d1b0216067afb236a56c7ac",
    "163421.54+571009.1": "b73b87d4fe949abbd5b5fe87ac759888e4f57443be16ac020f46597ce2546646",
}


def file(k):
    f = Path("1SWASP_J" + k + "_lc.tbl")
    url = (
        "https://exoplanetarchive.ipac.caltech.edu/data/ETSS/SuperWASP/TBL/DR1/tile246144/"
        + f.name
    )
    if not f.exists():
        time.sleep(4)
        r = requests.get(url, timeout=90)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest() == hashes[k]
        f.write_bytes(r.content)
    assert hashlib.sha256(f.read_bytes()).hexdigest() == hashes[k]
    return f, url


def observations(k, photometry=False):
    path, url = file(k)
    with path.open() as handle:
        rows = [v.split() for v in handle if v.strip() and v[0] not in ("|", chr(92))]
    assert all(len(r) == 14 for r in rows)
    clock = Time([float(r[9]) for r in rows], scale="utc", format="jd").tdb
    unit = SkyCoord(248.585, 57.163, unit="deg").cartesian.xyz.value
    corr = (unit @ get_body_barycentric("sun", clock).xyz / c).to_value(u.day)
    t = clock.jd - 2457000 + corr
    images = np.array([r[5] for r in rows])
    camera = np.array([s[:3] for s in images])
    ok = np.array([int(r[8]) == 32 for r in rows])
    y = (
        np.array([[float(r[j]) for j in (1, 2, 3, 4)] for r in rows])
        if photometry
        else None
    )
    return t, images, camera, ok, y


def test_windows(t, camera, ok, signal, margin=0.155):
    clean = ok & usable(t)
    inside = clean & (signal >= 500)
    cycle = np.rint((t - e) / p).astype(int)
    for n in np.unique(cycle[inside]):
        for cam in np.unique(camera[inside & (cycle == n)]):
            q = (cycle == n) & inside & (camera == cam)
            for js in np.split(
                np.flatnonzero(q)[np.argsort(t[q])],
                np.flatnonzero(np.diff(np.sort(t[q])) > 0.11) + 1,
            ):
                lo, hi = min(t[js]), max(t[js])
                c0 = (lo + hi) / 2
                take = clean & (camera == cam) & (abs(t - c0) < margin)
                core = take & (signal >= 500)
                side = take & (signal < 10)
                before = int((side & (t < lo)).sum())
                after = int((side & (t > hi)).sum())
                yes = core.sum() >= 4 and min(before, after) >= 5
                yield (
                    dict(
                        cam=cam,
                        n=n,
                        lo=lo,
                        hi=hi,
                        center=c0,
                        core=core.sum(),
                        before=before,
                        after=after,
                        expected=np.mean(signal[core]),
                        qualifies=int(yes),
                    ),
                    take,
                )


def run():
    manifest = []
    out = []
    detail = []
    for i, k in enumerate(hashes):
        t, ids, cam, ok, _ = observations(k)
        if not i:
            primary = set(ids)
        manifest.append(
            dict(
                k=k,
                url=file(k)[1],
                sha=hashes[k],
                n=len(t),
                images=len(set(ids)),
                match=len(set(ids) & primary),
                corrected=ok.sum(),
                cameras=" ".join(sorted(set(cam))),
            )
        )
        print(k, len(t), manifest[-1]["match"], Counter(cam))
        for name, m in fits():
            z = depth(t, m, h=0.025).sum(0)
            rows = list(test_windows(t, cam, ok, z))
            detail.extend(dict(k=k, model=name, **r) for r, _ in rows)
            out.append(
                dict(
                    k=k,
                    model=name,
                    n=len(rows),
                    measurements=sum(r["core"] for r, _ in rows),
                    good=sum(r["qualifies"] for r, _ in rows),
                )
            )
            if not i:
                print(
                    name,
                    out[-1]["measurements"],
                    len(rows),
                    out[-1]["good"],
                    flush=True,
                )
    write("cmwaspfiles.csv", manifest)
    write("cmwasp.csv", out)
    write("cmwasptimes.csv", detail)


if __name__ == "__main__":
    run()
