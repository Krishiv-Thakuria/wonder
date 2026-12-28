"""Check the exact public image inputs used by the published analyses.

Reads already cached files. No downloads. Run --write to make a NEW inventory
in a scratch checkout only. Without that option it compares to the snapshot.
"""
from argparse import ArgumentParser
import csv
from hashlib import sha256
from pathlib import Path
from urllib.parse import urlsplit
import io
import zipfile
import numpy as np
import pandas as pd
from astropy.io import fits
from common import DATA,OUT,POSITIONS,TESSCUT
from train import position,OTHER
from exposures import url
from phaseframes import image_url
from irframes import path
from tile import URL

INDEX=OUT/"archive_inputs.csv"


def resources():
    # Multiple experiments can select the same exposure.
    for name,make in [("exposures",url),("red_manifest",url),("forecast",url),("phase_frames",image_url)]:
        for row in pd.read_csv(OUT/(name+".csv")).itertuples():
            addr=make(row)
            yield "ZTF image",name,"images/"+Path(urlsplit(addr).path).name,addr
    for name in ["w2manifest","alert_manifest"]:
        for row in pd.read_csv(OUT/(name+".csv")).itertuples():
            f,addr=path(row)
            yield "NEOWISE image",name,"neoimg/"+f.name,addr
    for n in [21,56,*OTHER]:
        ra,dec=POSITIONS[n] if n in POSITIONS else position(n)
        for s in (6,33,87,111):
            addr=TESSCUT+f"?ra={ra}&dec={dec}&y=13&x=13&units=px&sector={s}"
            yield "TESS cutout","blinkers" if n in POSITIONS else "other",f"mon{n}_{s}.zip",addr
    yield "ZTF catalog","DR24","tile.parquet",URL
    from irfield import BASE,YEARS
    for year in YEARS:
        key=f"year{year}/neowiser-healpix_k5-year{year}.parquet/healpix_k0=5/healpix_k5=5909/part0.snappy.parquet"
        yield "NEOWISE catalog","field",f"neotile_year{year}_part0.snappy.parquet",BASE+key


def digest(name):
    file=DATA/name
    h=sha256()
    size=0
    if name.endswith(".zip"):
        # TESScut can regenerate timestamps and headers on each request.
        # Hash the time, quality and flux arrays through the frozen endpoint.
        with zipfile.ZipFile(file) as z:
            f,=[s for s in z.namelist() if s.endswith(".fits")]
            with fits.open(io.BytesIO(z.read(f))) as hdus:
                a=hdus[1].data
                keep=np.isfinite(a["TIME"])
                if name.endswith("_111.zip"):
                    keep&=a["TIME"]<=4390.352
                for col,dtype in [("TIME","<f8"),("QUALITY","<i4"),("FLUX","<f4")]:
                    v=np.array(a[col][keep],dtype=dtype)
                    if col!="QUALITY":
                        v[np.isnan(v)]=np.nan
                    h.update(v.tobytes())
                    size+=v.nbytes
    else:
        with file.open("rb") as stream:
            for chunk in iter(lambda:stream.read(2**20),b""):
                h.update(chunk)
                size+=len(chunk)
    return size,h.hexdigest()


def inventory():
    result={}
    for kind,group,name,link in resources():
        if name in result:
            assert result[name]["url"]==link
            result[name]["uses"]+="|"+group
            continue
        n,check=digest(name)
        result[name]=dict(type=kind,uses=group,file=name,bytes_hashed=str(n),sha256=check,url=link)
    return list(result.values())


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="Replace the published checksum table")
    args=parser.parse_args()
    if not (DATA/"flac").is_file():
        raise SystemExit("Missing member catalog. Run the analysis before checking the archive cache.")
    rows=inventory()
    print(pd.DataFrame(rows).groupby("type").size().to_string())
    print("Used in more than one selection",sum("|" in row["uses"] for row in rows))
    if args.write:
        with INDEX.open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    else:
        with INDEX.open(newline="") as f:
            published={r["file"]:r for r in csv.DictReader(f)}
        changed=[]
        for row in rows:
            key=row["file"]
            if row!=published.pop(key,None):
                changed.append(key)
        if changed or published:
            raise SystemExit(f"Different inputs: {changed}. Missing: {list(published)}")
        print(f"All {len(rows)} inputs match.")


if __name__=="__main__":
    main()
