"""How a catalog period error can turn a transit into an apparent brightening."""

from trojantest import metrics, read, base, write, tess, segments, np
from trojanflux import folder, mask, phase
import sys, requests


def retrieve():
    q = "select pl_name,pl_orbper,pl_tranmid,pl_trandur,pl_trandep,pl_refname from ps where pl_name='TOI-431 b'"
    r = requests.get(
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        params=dict(query=q, format="csv"),
        timeout=80,
    )
    r.raise_for_status()
    (base / "ephem431.csv").write_bytes(r.content)


def run():
    k = "31374837"
    source = read(base / "ephem431.csv")
    r = next(v for v in read(base / "trojanplan.csv") if v["id"] == "28")
    assert r["tic"] == k
    fields, jobs, _ = segments()
    masks = fields[k]
    clk = next(m for m in masks if m["pl_name"] == r["planet"])
    curves = []
    scores = []
    files = jobs[k]
    for alias in ("OSBORN", "KOKORI", "EXOFOP"):
        entry = next(row for row in source if alias in row["pl_refname"])
        p, e = float(entry["pl_orbper"]), float(entry["pl_tranmid"]) - 2457000
        fresh = [
            dict(m, pl_orbper=str(p), pl_tranmid=str(e + 2457000))
            if m["pl_name"] == r["planet"]
            else m
            for m in masks
        ]
        c = dict(r, period=p, epoch=e)
        for test, clock, s, ignore in [
            ("planet", c, 1, r["planet"]),
            ("old_offset", r, -1, None),
            ("new_offset", dict(c, epoch=e + p / 6), -1, None),
        ]:
            ev, sim = tess(clock, fresh, files, ignore=ignore)
            z, _ = metrics((ev, sim), s)
            for group in ["all"] + [v.split("-")[1] for v in files]:
                sub = [
                    v
                    for v in ev
                    if group == "all" or group == v["file_key"].split("-")[1]
                ]
                if not sub:
                    continue
                y = np.array([[v["depth1"], v["depth2"]] for v in sub])
                vals = np.array([[v["z1"], v["z2"]] for v in sub])
                stat = (s * vals.sum(0)).min() / np.sqrt(len(sub))
                scores.append(
                    dict(
                        alias=alias,
                        test=test,
                        sector=group,
                        n=len(y),
                        score=stat,
                        corrected=y[:, 0].mean(),
                        raw=y[:, 1].mean(),
                    )
                )
                if group == "all":
                    assert np.isclose(stat, z["weak"])
                    print(
                        alias,
                        test,
                        len(y),
                        round(float(stat), 2),
                        np.round(y.mean(0), 1),
                    )
        if alias != "EXOFOP":
            continue
        for f in files:
            with np.load(folder / (f + ".npz")) as h:
                a = h["a"]
            use = mask(a[:, 0], masks, ignore=r["planet"])
            t = a[use, 0]
            y = a[use, 1]
            # Measure the profile relative to the original planet times using local normalization.
            p0 = float(clk["pl_orbper"])
            e0 = float(clk["pl_tranmid"]) - 2457000
            cycles = np.rint((t - e0) / p0).astype(int)
            dt = (t - e0 - p0 * cycles) * 1440
            predicted = -phase(t - dt / 1440, p, e) * 1440
            flux = np.zeros_like(t)
            for i in np.unique(cycles):
                q = cycles == i
                baseobs = q & ((dt < -45) | (dt > 190))
                if sum(baseobs) < 25:
                    flux[q] = np.nan
                else:
                    flux[q] = (y[q] / np.median(y[baseobs]) - 1) * 1e6
            sector = f.split("-")[1]
            print(sector, "expected offset", round(float(np.median(predicted)), 1))
            for center in range(-70, 201, 5):
                j = (abs(dt - center) < 2.5) & np.isfinite(flux)
                if j.sum() >= 8:
                    curves.append(
                        dict(
                            sector=sector,
                            minute=center,
                            ppm=np.median(flux[j]),
                            n=sum(j),
                            predicted=np.median(predicted),
                        )
                    )
    write("lag431.csv", scores)
    write("lag431shape.csv", curves)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        retrieve()
    run()
