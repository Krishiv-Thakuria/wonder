"""Choose ZTF images by the Mon-21 ASAS-SN phase model, before aperture photometry."""
from urllib.parse import urlencode
import numpy as np
import pandas as pd
from astropy.table import Table
from common import POSITIONS, OUT, get
from exposures import BASE, IMAGE_DIR
from modulation import patrol,fit,wave,PERIOD

MANIFEST=OUT/"phase_frames.csv"


def select():
    ra,dec=POSITIONS[21]
    url=BASE+"search/ztf/products/sci?"+urlencode({"POS":f"{ra},{dec}"})
    path=get("metamon21",url,b"\\",pause=8)
    z=Table.read(path,format="ascii.ipac").to_pandas()
    z=z[(z.field==513)&(z.rcid==22)&(z.fid==1)&(z.infobits==0)&(z.exptime==30)&
        (z.seeing<3)&(z.maglimit>19.8)&(z.obsdate<"2026-07")].copy()
    z["date"]=z.obsdate.str[:10]
    z["year"]=z.date.str[:4].astype(int)-(z.date.str[5:7].astype(int)<7)
    z["quality"]=z.seeing-.6*(z.maglimit-20)+.3*z.airmass
    z=z.sort_values(["quality","filefracday"]).drop_duplicates("date")
    v=patrol(21)
    p=PERIOD[21]
    rows=[]
    for year in [2019,2023,2025]:
        a=v[v.year==year]
        model=fit(a,p)
        q=z[z.year==year].copy()
        if year==2025:
            q=q[q.date>="2025-11-01"].copy()
        # UTC image times suffice for selecting weeks. These are not transit fits.
        q["model_mjy"]=wave(q.obsjd-2457000,p,model)
        q=q.sort_values(["model_mjy","filefracday"])
        print(year,len(a),len(q),model["amp"],q.model_mjy.iloc[[0,5,-6,-1]].values)
        assert len(q)>=12
        rows.extend([q.head(6).assign(group="low"),q.tail(6).assign(group="high")])
    return pd.concat(rows)[["year","date","filefracday","seeing","maglimit","airmass","obsjd",
                            "model_mjy","group"]].reset_index(drop=True)


def image_url(row):
    s=str(row.filefracday)
    name=f"ztf_{s}_000513_zg_c06_o_q3_sciimg.fits"
    return BASE+f"data/ztf/products/sci/{s[:4]}/{s[4:8]}/{s[8:]}/{name}"


def fetch():
    IMAGE_DIR.mkdir(exist_ok=True)
    for row in pd.read_csv(MANIFEST).itertuples():
        u=image_url(row)
        get("images/"+u.split("/")[-1],u,b"SIMPLE",pause=12)


if __name__=="__main__":
    if not MANIFEST.exists():
        select().to_csv(MANIFEST,index=False,float_format="%.9f")
    fetch()
