"""Do other satellites have usable observations of CM Dra at the predicted times?"""

from dr4photo import retrieve, clean, Time, np, write
from cmvalidate import (
    statekeys,
    array,
    inc,
    ab,
    rad,
    re,
    t0,
    pair,
    source,
    ratio,
    solve_ivp,
    double,
)
from cmwindow import pb, ep
import sys, requests

targets = [1431176943768690816, 1431176943768691328, 1431176943768690560]
query = "SELECT TOP 50 ra, dec FROM cheops.observation_request WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',248.58,57.166,0.12))"


def cheops():
    r = requests.get(
        "https://emds.esac.esa.int/service/tap/sync",
        params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query),
        timeout=80,
    )
    r.raise_for_status()
    q = r.text.strip().splitlines()
    assert q[0].strip() == "ra,dec"
    print("CHEOPS requests", len(q) - 1, flush=True)
    print(q[:3])


def norm(x):
    y = clean(x)
    ok = np.isfinite(y)
    y[ok] = Time(2455197.5, y[ok], format="jd", scale="tcb").tdb.jd - 2457000
    return y


def table():
    rows = []
    meta = []
    for k, s in enumerate(targets):
        a, h = retrieve("cmfield" + str(k), s)
        meta.append(dict(k=k, source=s, count=len(a), sha=h))
        for band in ["g", "bp", "rp"]:
            t = norm(a[band + "_obs_time"])
            rows.extend(
                dict(
                    k=k,
                    source=s,
                    band=band,
                    transit=str(a["transit_id"][ix]),
                    btjd=t[ix],
                )
                for ix in np.flatnonzero(np.isfinite(t))
            )
    write("cmvisits.csv", rows)
    write("cmvisits_files.csv", meta)
    return rows


def check(q, t):
    # Integrate back in time with an alternative solver, evaluating positions
    # at Gaia observation times and on a short, regularly spaced time grid
    # to measure how far away the nearest prediction fell.
    v = array(q, statekeys)
    tmin = t.min() - 17
    tmax = t.max() + 17
    assert tmax < t0
    out = solve_ivp(
        double,
        (t0, tmin),
        v,
        rtol=1e-11,
        atol=1.0e-13,
        method="DOP853",
        max_step=0.25,
        dense_output=True,
    )
    assert out.success

    def sep(u):
        x, y, z = out.sol(u)[:3]
        bx, bz = pair(u)
        return np.min(
            [
                np.hypot(x - f * bx, y * np.sin(inc) + (z - f * bz) * np.cos(inc))
                * ab
                / (r + re * float(q["earth"]))
                for r, f in zip(rad, [-ratio[0], ratio[1]])
            ],
            axis=0,
        ) + 100 * (z < 0)

    d = sep(t)
    phase = np.arange(tmin, tmax, 4 / 1440.0)
    distance = sep(phase)
    ok = distance < 1
    hits = phase[ok]
    where = np.searchsorted(hits, t)
    left = hits[np.maximum(0, where - 1)]
    right = hits[np.minimum(len(hits) - 1, where)]
    close = np.minimum(abs(t - left), abs(t - right)) * 1440
    return d, np.where(d < 1, 0.0, close)


def main():
    if "--cheops" in sys.argv:
        cheops()
    rows = table()
    records = []
    fits = [v for v in source("cmshape.csv") if v["way"] == "1"]
    fits.extend(
        [v for v in source("cmomit.csv") if v["key"] == "sap" and int(v["omit"]) > 0]
    )
    t = np.array([r["btjd"] for r in rows])
    for r in fits:
        d, delta = check(r, t)
        for j, v in enumerate(rows):
            records.append(
                {
                    **v,
                    "model": r["key"],
                    "omit": r.get("omit", "none"),
                    "star_gap": d[j],
                    "distance_min": delta[j],
                    "eclipse": int(
                        abs((t[j] - ep + pb / 4) % (pb / 2) - pb / 4) < 0.045
                    ),
                }
            )
        print(
            r["key"],
            r.get("omit", "none"),
            [
                (
                    k,
                    sum(
                        d[
                            [
                                j
                                for j, q in enumerate(rows)
                                if q["k"] == k and q["band"] == "g"
                            ]
                        ]
                        < 1
                    ),
                    round(min(delta[j] for j, q in enumerate(rows) if q["k"] == k)),
                )
                for k in range(3)
            ],
            flush=True,
        )
        write("cmvisit_predictions.csv", records)


if __name__ == "__main__":
    main()
