"""Select paired ZTF images using only image-level metadata, before photometry."""
from urllib.parse import urlencode
import pandas as pd
from astropy.table import Table
from common import DATA, OUT, get

BASE="https://irsa.ipac.caltech.edu/ibe/"
IMAGE_DIR=DATA/"images"


def url(row):
    stamp=str(row.filefracday)
    filename=f"ztf_{stamp}_000513_{row.filtercode}_c02_o_q2_sciimg.fits"
    return BASE+f"data/ztf/products/sci/{stamp[:4]}/{stamp[4:8]}/{stamp[8:]}/{filename}"


def choose():
    args={"POS":"100.25,9.6","WHERE":"field=513 AND ccdid=2 AND qid=2"}
    path=get("imeta2",BASE+"search/ztf/products/sci?"+urlencode(args),b"\\")
    q=Table.read(path,format="ascii.ipac").to_pandas()
    q=q[(q.fid<=2)&(q.infobits==0)&(q.exptime==30)&(q.seeing<3)&(q.maglimit>19.8)].copy()
    q["night"]=q.obsdate.str[:10]
    month=q.obsdate.str[5:7].astype(int)
    q["season"]=q.obsdate.str[:4].astype(int)-(month<7)
    q["half"]=(month<=6).astype(int)
    q=q[q.season.between(2018,2024)]
    q["penalty"]=q.seeing-.6*(q.maglimit-20)+.3*q.airmass
    q=q.sort_values(["penalty","filefracday"]).drop_duplicates(["night","fid"])
    both=q.groupby("night").filter(lambda day:len(day)==2)
    both["score"]=both.groupby("night").penalty.transform("sum")
    top=both.sort_values(["score","night"]).drop_duplicates(["season","half","fid"])
    result=top.sort_values(["season","half","fid"])[
        ["season","half","night","fid","filtercode","filefracday","seeing","maglimit","airmass","obsjd"]]
    assert len(result)==28
    return result


def fetch():
    IMAGE_DIR.mkdir(exist_ok=True)
    manifest=OUT/"exposures.csv"
    if not manifest.exists():
        choose().to_csv(manifest,index=False)
    for row in pd.read_csv(manifest).itertuples():
        u=url(row)
        name="images/"+u.rsplit("/",1)[1]
        get(name,u,b"SIMPLE",pause=9)


if __name__=="__main__":
    fetch()
