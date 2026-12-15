"""Assess visit coverage and sensitivity to unusual individual DR4 CCD measurements."""

import sys
from dr4photo import retrieve, sources, clean, np, write
from beatlist import read


def fetch():
    rows = []
    meta = []
    for k, sid in sources.items():
        a, h = retrieve(k, sid, "EPOCH_PHOTOMETRY_CCD")
        meta.append(dict(star=k, source_id=sid, n=len(a), sha256=h))
        for r in a:
            key = dict(star=k, transit_id=int(r["transit_id"]))
            f, e, t = map(
                lambda c: clean(r[c]), ["af_flux", "af_flux_error", "af_obs_time"]
            )
            assert len(f) == len(t) == len(e) == 9
            for i in range(9):
                rows.append(
                    dict(
                        **key,
                        af=i + 1,
                        time=t[i],
                        flux=f[i],
                        error=e[i],
                        phot=int(r["phot_ccd_proc_flags"][i + 1]),
                        acq=int(r["ccd_acq_flags"][i + 1]),
                    )
                )
    write("dr4ccdfiles.csv", meta)
    write("dr4ccdraw.csv", rows)


def percent(a):
    return 100 * (1 - a)


def med(y, axis=1):
    out = np.full(len(y), np.nan)
    ok = np.isfinite(y).any(axis)
    out[ok] = np.nanmedian(y[ok], axis=axis)
    return out


def test():
    raw = read("dr4ccdraw.csv")
    visits = read("dr4result.csv")
    idx = {}
    for v in raw:
        idx.setdefault((v["star"], v["transit_id"]), []).append(v)
    assert len(idx) == len(visits)
    out = []
    for k in sources:
        a = [r for r in visits if r["star"] == k]
        event = np.array(
            [
                int(r["inside"]) or float(r["model0"]) > 0 or float(r["model1"]) > 0
                for r in a
            ],
            bool,
        )

        def field(c):
            return np.array([[float(v[c]) for v in idx[k, r["transit_id"]]] for r in a])

        f = field("flux")
        flags = field("phot").astype(int)
        assert f.shape == (len(a), 9)
        assert np.all(field("af") == np.arange(1, 10))
        ok = np.isfinite(f) & (f > 0)
        valid = ok & ((flags & (64 | 128)) == 0)
        z = f / np.nanmedian(np.where(ok[~event], f[~event], np.nan), axis=0)
        whole = med(np.where(ok, z, np.nan))
        trimmed = med(np.where(valid, z, np.nan))
        for i, r in enumerate(a):
            row = dict(
                star=k,
                transit_id=r["transit_id"],
                btjd=r["btjd"],
                event=int(event[i]),
                dx_h=r["dt"],
                published=float(r["g_depth"]),
                n_all=ok[i].sum(),
                rejected=((flags[i] & 128) > 0).sum(),
                n_clean=valid[i].sum(),
            )
            for j, u in enumerate([whole, trimmed]):
                comp = u[~event]
                m = np.nanmedian(comp)
                d = percent(u / m)
                row.update(
                    {
                        p + str(j): val
                        for p, val in dict(
                            depth=d[i],
                            mad=1.4826 * np.nanmedian(abs(comp / m - 1)) * 100,
                            rank=sum(d >= d[i]) if np.isfinite(d[i]) else 0,
                            n=np.isfinite(u).sum(),
                        ).items()
                    }
                )
            out.append(row)
            if event[i]:
                print(
                    k,
                    round(float(r["dt"]), 2),
                    "%.2f -> %.2f -> %.2f (scatter %.2f)"
                    % (row["published"], row["depth0"], row["depth1"], row["mad1"]),
                    row["n_clean"],
                    row["rank1"],
                )
                if k == "6257b" and int(r["inside"]):
                    print("loss %", percent(z[i]).round(3), flags[i])
    write("dr4ccdtest.csv", out)
    match = []
    for fieldname in ["6257", "1438"]:
        bright = [r for r in visits if r["star"] == fieldname + "b"]
        faint = [r for r in visits if r["star"] == fieldname + "f"]
        ft = np.array([float(r["btjd"]) for r in faint])
        for b in bright:
            dt = 86400 * (ft - float(b["btjd"]))
            j = np.argmin(abs(dt))
            match.append(
                dict(
                    field=fieldname,
                    transit_id=b["transit_id"],
                    btjd=b["btjd"],
                    inside=int(b["inside"]),
                    event=int(
                        bool(
                            int(b["inside"])
                            or float(b["model0"]) > 0
                            or float(b["model1"]) > 0
                        )
                    ),
                    matched=int(abs(dt[j]) <= 90),
                    nearest_seconds=dt[j],
                )
            )
        for cond in [0, 1]:
            v = [r for r in match if r["field"] == fieldname and r["event"] == cond]
            print(fieldname, cond, sum(q["matched"] for q in v), "of", len(v))
    write("dr4matches.csv", match)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch()
    else:
        test()
