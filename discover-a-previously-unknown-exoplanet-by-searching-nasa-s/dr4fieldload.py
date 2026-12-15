import requests, time, io, zipfile
from pathlib import Path
from beatlist import read


def download():
    ids = list(dict.fromkeys(v["id"] for v in read("dr4controls.csv")))
    for i in range(0, len(ids), 18):
        f = Path("field%02d.zip" % i)
        if not f.exists():
            time.sleep(12)
            p = dict(
                RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
                ID=",".join(ids[i : i + 18]),
                RELEASE="Gaia DR4",
                DATA_STRUCTURE="DATAMODEL_STANDARD",
                FORMAT="votable",
            )
            r = requests.get(
                "https://gea.esac.esa.int/data-server/data", params=p, timeout=720
            )
            print(i, r.status_code, len(r.content), r.content[:58])
            if not r.ok or not r.content.startswith(b"PK"):
                break
            f.write_bytes(r.content)
        with zipfile.ZipFile(f) as z:
            print(len(z.filelist), z.namelist()[:1])


import sys
from dr4photo import clean, Time, np, Table, sha256, write


def extract(partial=False):
    ids = list(dict.fromkeys(v["id"] for v in read("dr4controls.csv")))
    files = []
    data = []
    for i in range(0, len(ids), 18):
        f = Path("field%02d.zip" % i)
        if partial and not f.exists():
            continue
        with zipfile.ZipFile(f) as z:
            for sid in ids[i : i + 18]:
                name = f"EPOCH_PHOTOMETRY_Gaia_DR4_{sid}.xml"
                b = z.read(name)
                assert b'timeorigin="2455197.5" timescale="TCB"' in b
                assert any(
                    b'name="source_id"' in t and f'value="{sid}"'.encode() in t
                    for t in b.splitlines()
                )
                a = Table.read(io.BytesIO(b), format="votable")
                files.append(
                    dict(source_id=sid, file=name, sha=sha256(b).hexdigest(), n=len(a))
                )
                t = clean(a["g_obs_time"])
                ok = np.isfinite(t)
                t[ok] = (
                    Time(2455197.5, t[ok], scale="tcb", format="jd").tdb.jd - 2457000.0
                )
                flux = clean(a["g_flux"])
                err = clean(a["g_flux_error"])
                for j, r in enumerate(a):
                    data.append(
                        dict(
                            source_id=sid,
                            transit_id=int(r["transit_id"]),
                            btjd=t[j],
                            flux=flux[j],
                            err=err[j],
                        )
                    )
    write("dr4fieldfiles.csv", files)
    write("dr4fieldflux.csv", data)
    print(len(files), "files", len(data), "visits")


if __name__ == "__main__":
    if "--partial" not in sys.argv:
        download()
    extract("--partial" in sys.argv)
