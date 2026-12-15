"""Do the timing predictions agree with independent mid-infrared measurements?"""

from otherdates import leads, Path, read, write, Time, SkyCoord, np, requests, time
from astropy.coordinates import get_body_barycentric
import astropy.units as u
from hashlib import sha256

root = "https://irsa.ipac.caltech.edu/TAP/sync"
base = Path(__file__).parent
eph = {
    1438: [(5.1396666, 3641.839847, 0.12), (9.4280902, 3632.101735, 0.14)],
    6257: [
        (6.545243627156912, 1796.043902, 4.32949 / 24),
        (3.0464585880289534, 1790.88504, 3.405344 / 24),
    ],
}


def fetch(k):
    _, ra, dec = leads[k]
    q = f"SELECT TOP 30000 ra,dec,mjd,source_id,w1mpro,w1sigmpro,w1rchi2,w2mpro,w2sigmpro,w2rchi2,cc_flags,ph_qual,qi_fact,qual_frame,saa_sep,moon_masked,w1sat,w2sat FROM neowiser_p1bs_psd WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.005))=1"
    f = Path(f"ir{k}.csv")
    if not f.exists():
        time.sleep(4)
        r = requests.get(
            root,
            params={"QUERY": q, "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv"},
            timeout=330,
        )
        r.raise_for_status()
        assert "mjd" in r.text[:115]
        f.write_bytes(r.content)
    return f


def load(k):
    f = fetch(k)
    rows = read(f)
    assert len(rows) < 30000

    def ok(r):
        return (
            r["ph_qual"][:2] == "AA"
            and r["cc_flags"][:2] == "00"
            and r["moon_masked"] == "00"
            and float(r["saa_sep"]) > 5
            and int(r["qual_frame"]) == 10
            and float(r["qi_fact"]) >= 0.9
            and all(
                r["w" + j + "sat"]
                and float(r["w" + j + "sat"]) == 0
                and r["w" + j + "rchi2"]
                and float(r["w" + j + "rchi2"]) <= 3
                for j in "12"
            )
        )

    selected = sorted([v for v in rows if ok(v)], key=lambda v: float(v["mjd"]))
    _, ra, dec = leads[k]
    sky = SkyCoord(ra, dec, unit="deg")
    coords = SkyCoord(
        *np.array([(v["ra"], v["dec"]) for v in selected], float).T, unit="deg"
    )
    selected = [v for v, x in zip(selected, sky.separation(coords).arcsec) if x < 2]
    dates = np.array([float(v["mjd"]) for v in selected])
    assert len(np.unique(dates)) == len(dates)
    t = Time(
        dates - np.where(dates < 57196.47882488, 1.57, 0.57) / 86400,
        format="mjd",
        scale="utc",
    )
    light = (
        sky.cartesian.xyz.value
        @ get_body_barycentric("earth", t).xyz.to_value(u.au)
        * 499.004784
        / 86400
    )
    bt = t.tdb.jd - 2457000 + light
    y = 10 ** (-0.4 * np.array([(z["w1mpro"], z["w2mpro"]) for z in selected], float))
    keep = np.ones(len(bt), bool)
    for p, e, h in eph[k]:
        keep &= abs((bt - e + p / 2) % p - p / 2) > h
    t, y = bt[keep], y[keep]
    group = np.cumsum(np.diff(t, prepend=t[0]) > 10)
    return (
        t,
        y,
        group,
        dict(
            toi=k,
            sha=sha256(f.read_bytes()).hexdigest(),
            rows=len(rows),
            selected=len(bt),
            clean=len(t),
            visits=len(set(group)),
        ),
    )


def clocks(k):
    if k == 1438:
        z = read(base / "physical1438.csv")
        yield (
            "target",
            np.array(
                [[v[s] for s in ("period", "btjd400", "hours")] for v in z], float
            ),
        )
    else:
        for mode in ["target", "neighbor"]:
            z = [
                v
                for v in read(base / "model6257.csv")
                if v["mode"] == mode and v["col"] == "0" and v["group"] == "combined"
            ]
            yield (
                mode,
                np.array(
                    [[v[s] for s in ("period", "btjd80", "duration")] for v in z], float
                ),
            )


def test(t, y, g, clocks):
    p, e, h = clocks.T[:, :, None]
    delta = abs((t - e + p / 2) % p - p / 2)
    count = np.zeros(len(clocks), int)
    visits = count.copy()
    signal = np.zeros((len(clocks), 2))
    events = []
    for id in np.unique(g):
        ix = np.flatnonzero(g == id)
        if len(ix) < 9:
            continue
        mask = delta[:, ix] < (h / 48)
        out = delta[:, ix] > h / 24
        rows = np.flatnonzero((mask.sum(1) > 0) & (out.sum(1) >= 8))
        if not len(rows):
            continue
        ref = np.nanmedian(
            np.where(out[rows, :, None], y[ix][None, :, :], np.nan), axis=1
        )
        z = (
            1 - (mask[rows] @ y[ix]) / np.maximum(1, mask[rows].sum(1))[:, None] / ref
        ) * 1.0e6
        n = mask[rows].sum(1)
        signal[rows] += z * n[:, None]
        count[rows] += n
        visits[rows] += 1
        if rows[0] == 0:
            for j in ix[mask[0]]:
                val = (1 - y[j] / ref[0]) * 1.0e6
                events.append(
                    dict(
                        visit=id,
                        time=t[j],
                        offset_hours=24
                        * ((t[j] - e[0, 0] + p[0, 0] / 2) % p[0, 0] - p[0, 0] / 2),
                        w1=val[0],
                        w2=val[1],
                    )
                )
    return count, visits, signal / np.maximum(1, count[:, None]), events


def run():
    stats = []
    records = []
    rot = []
    inputs = []
    for k in leads:
        t, y, g, source = load(k)
        print(k, len(t), flush=True)
        inputs.append(source)
        for model, cl in clocks(k):
            p, e, h = cl[0]
            grid = cl[0] + np.column_stack(
                (np.zeros(2048), p * np.arange(2048) / 2048, np.zeros(2048))
            )
            n, vis, z, ev = test(t, y, g, grid)
            counts, _, draws, _ = test(t, y, g, cl)
            assert counts[0] == n[0] and np.allclose(draws[0], z[0]) and len(ev) == n[0]
            assert n[0] > 0
            pair = z.mean(1)
            good = (n >= 0.7 * n[0]) & (n <= 1.3 * n[0])
            good[0] = False
            assert sum(good) > 50
            control = pair[good]
            levels = np.percentile(control, [16, 50, 84, 99])
            records.extend(dict(toi=k, mode=model, **v) for v in ev)
            for i in range(2048):
                rot.append(
                    dict(
                        toi=k,
                        mode=model,
                        index=i,
                        n=n[i],
                        visits=vis[i],
                        w1=z[i, 0],
                        w2=z[i, 1],
                        keep=int(good[i]),
                    )
                )
            sample = draws[1:][counts[1:] > 0].mean(1)
            r = dict(
                toi=k,
                mode=model,
                n=n[0],
                visits=vis[0],
                w1=z[0, 0],
                w2=z[0, 1],
                mean=pair[0],
                comparisons=sum(good),
                ge=sum(control >= pair[0]),
                q16=levels[0],
                q50=levels[1],
                q84=levels[2],
                q99=levels[3],
                clock_draws=len(sample),
                clock_low=np.percentile(sample, 16) if len(sample) else "",
                clock_high=np.percentile(sample, 84) if len(sample) else "",
            )
            print(
                model,
                n[0],
                vis[0],
                np.round(z[0]),
                round(pair[0]),
                sum(control >= pair[0]),
                sum(good),
                levels.round(1),
                flush=True,
            )
            stats.append(r)
    write("irfields.csv", inputs)
    write("irsummary.csv", stats)
    write("irevents.csv", records)
    write("irrot.csv", rot)


if __name__ == "__main__":
    run()
