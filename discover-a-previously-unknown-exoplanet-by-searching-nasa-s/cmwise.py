"""NEOWISE time coverage along the binary's track without retrieving magnitudes."""

from cmground import (
    r0,
    d0,
    distance,
    Time,
    Path,
    requests,
    SkyCoord,
    u,
    hashlib,
    csv,
    np,
    write,
    ep,
    pb,
)
from cmnext import get_body_barycentric, fits, depth

root = "https://irsa.ipac.caltech.edu/TAP/sync"
fields = "ra,dec,mjd,source_id,w1sigmpro,w1rchi2,w2sigmpro,w2rchi2,cc_flags,ph_qual,qi_fact,qual_frame,saa_sep,moon_masked,w1sat,w2sat"


def query(bright=False):
    cols = fields + (",w1mpro,w2mpro" if bright else "")
    q = f"SELECT TOP 30000 {cols} FROM neowiser_p1bs_psd WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r0},{d0},0.006))=1"
    path = Path("cmwiseflux.csv" if bright else "cmwisemeta.csv")
    if not path.exists():
        v = requests.get(
            root,
            params={"QUERY": q, "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv"},
            timeout=210,
        )
        v.raise_for_status()
        assert "mjd" in v.text[:140] and len(v.content) < 10e6
        path.write_bytes(v.content)
    with path.open() as f:
        rows = list(csv.DictReader(f))
    assert 0 < len(rows) < 30000
    return rows, dict(
        n=len(rows), sha256=hashlib.sha256(path.read_bytes()).hexdigest(), adql=q
    )


def qualify(rows):
    mjd = np.array([float(r["mjd"]) for r in rows])
    ra, dec = np.array([[float(r[k]) for k in ["ra", "dec"]] for r in rows]).T
    delta = distance(ra, dec, Time(mjd, format="mjd", scale="utc").jyear - 2016)
    a = []
    for r, d in zip(rows, delta):
        if d >= 1.5:
            continue
        ok = (
            r["ph_qual"][:2] == "AA"
            and r["cc_flags"][:2] == "00"
            and r["moon_masked"] == "00"
            and float(r["saa_sep"]) > 5
            and int(r["qual_frame"]) == 10
            and float(r["qi_fact"]) >= 0.9
        )
        if not ok:
            continue
        if not all(
            r["w" + i + "sat"]
            and float(r["w" + i + "sat"]) <= 0.1
            and r["w" + i + "rchi2"]
            and float(r["w" + i + "rchi2"]) <= 5
            and r["w" + i + "sigmpro"]
            for i in "12"
        ):
            continue
        a.append(dict(**r, offset=d))
    print("within 1.5 arcsec", sum(delta < 1.5), "selected", len(a))
    return sorted(a, key=lambda r: float(r["mjd"]))


def timing(rows):
    mjd = np.array([float(r["mjd"]) for r in rows])
    assert len(mjd) == len(np.unique(mjd))
    t = Time(
        mjd - np.where(mjd < 57196.47882488, 1.57, 0.57) / 86400,
        format="mjd",
        scale="utc",
    )
    unit = SkyCoord(r0, d0, unit="deg").cartesian.xyz.value
    return (
        t.tdb.jd
        - 2457000
        + unit
        @ get_body_barycentric("earth", t).xyz.to_value(u.au)
        * 499.004784
        / 86400
    )


def main():
    records, info = query()
    a = qualify(records)
    if not a:
        return
    t = timing(a)
    keep = abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.065
    groups = np.cumsum(np.diff(t, prepend=t[0]) > 10)
    print(info["n"], len(t), sum(keep), len(set(groups)), min(t), max(t))
    fn = list(fits())
    z = np.array([depth(t, r, h=0.025).sum(0) for _, r in fn])
    print("coverage >500", [(key, sum((v > 500) & keep)) for (key, _), v in zip(fn, z)])
    print(
        "median errors",
        np.median(
            np.array([[float(r["w" + j + "sigmpro"]) for j in "12"] for r in a]), axis=0
        ),
    )
    print("unsaturated", sum(float(r["w1sat"]) + float(r["w2sat"]) == 0 for r in a))
    for r, q, g, ok, k in zip(a, t, groups, keep, z.T):
        r.update(btjd=q, visit=g, keep=int(ok), **dict(zip([key for key, _ in fn], k)))
    write("cmwisetimes.csv", a)
    write("cmwisesource.csv", [info])


if __name__ == "__main__":
    main()
