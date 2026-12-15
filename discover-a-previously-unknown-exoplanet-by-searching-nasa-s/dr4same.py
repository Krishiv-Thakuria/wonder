"""Fetch the individual Gaia readings for the bright field controls."""

from pathlib import Path
import requests, zipfile
from beatlist import read


def fetch():
    v = [r for r in read("dr4neighbors.csv") if r["star"] == "6257b"]
    keys = sorted(r["sid"] for r in v)
    assert len(keys) == 15
    f = Path("af_field.zip")
    if not f.exists():
        p = dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY_CCD",
            ID=",".join(keys),
            RELEASE="Gaia DR4",
            DATA_STRUCTURE="DATAMODEL_STANDARD",
            FORMAT="votable",
        )
        r = requests.get(
            "https://gea.esac.esa.int/data-server/data", params=p, timeout=900
        )
        r.raise_for_status()
        assert r.content.startswith(b"PK")
        f.write_bytes(r.content)
    with zipfile.ZipFile(f) as z:
        print(len(z.filelist), z.namelist()[:1])


import io, sys
from dr4photo import Table, np, clean, sha256, write


def unpack():
    fetch()
    rows = []
    product = []
    with zipfile.ZipFile("af_field.zip") as arc:
        for name in arc.namelist():
            sid = name.split("_")[-1].split(".")[0]
            b = arc.read(name)
            assert any(
                b'name="source_id"' in t and f'value="{sid}"'.encode() in t
                for t in b.splitlines()
            )
            a = Table.read(io.BytesIO(b), format="votable")
            product.append(dict(sid=sid, sha=sha256(b).hexdigest(), n=len(a)))
            for v in a:
                f = clean(v["af_flux"])
                w = clean(v["phot_ccd_proc_flags"])
                rows.append(
                    dict(
                        sid=sid,
                        visit=int(v["transit_id"]),
                        **{f"f{j + 1}": f[j] for j in range(9)},
                        **{f"flag{j + 1}": int(w[j + 1]) for j in range(9)},
                    )
                )
    write("dr4samefiles.csv", product)
    write("dr4sameraw.csv", rows)


def compare():
    checks = [r for r in read("dr4neighbors.csv") if r["star"] == "6257b"]
    rec = read("dr4sameraw.csv")
    target = next(
        r for r in read("dr4result.csv") if r["star"] == "6257b" and int(r["inside"])
    )
    checks.append(
        dict(
            sid="TOI-6257",
            visit=target["transit_id"],
            row=7,
            G=11.052,
            depth=target["g_depth"],
            dt=0.0,
        )
    )
    targetrows = read("dr4ccdraw.csv")
    for v in read("dr4result.csv"):
        if v["star"] != "6257b":
            continue
        t = v["transit_id"]
        c = [r for r in targetrows if r["transit_id"] == t]
        assert len(c) == 9
        rec.append(
            dict(
                sid="TOI-6257",
                visit=t,
                **{"f" + r["af"]: r["flux"] for r in c},
                **{"flag" + r["af"]: r["phot"] for r in c},
            )
        )
    out = []
    for v in checks:
        a = [r for r in rec if r["sid"] == v["sid"]]
        (visit,) = [r for r in a if r["visit"] == v["visit"]]
        mat = np.array([[float(r[f"f{j + 1}"]) for j in range(9)] for r in a])
        row = np.array([r["visit"] == v["visit"] for r in a])
        d = 100 * (1 - mat / np.nanmedian(mat[~row], axis=0))
        z = d[row][0]
        flags = [int(visit[f"flag{j + 1}"]) for j in range(9)]
        other = np.r_[z[:3], z[5:]]
        result = dict(
            sid=v["sid"],
            visit=v["visit"],
            row=v["row"],
            G=v["G"],
            seconds=v["dt"],
            reported=v["depth"],
            median=np.nanmedian(z),
            four_five=np.nanmean(z[3:5]),
            rest=np.nanmedian(other),
            flag4=flags[3],
            flag5=flags[4],
            **{f"d{j + 1}": val for j, val in enumerate(z)},
        )
        out.append(result)
        print(
            v["sid"],
            v["row"],
            *[round(float(result[k]), 3) for k in ["reported", "d4", "d5", "rest"]],
            flags[3:5],
        )
    write("dr4same.csv", out)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        unpack()
    else:
        compare()
