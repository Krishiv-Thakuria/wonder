"""Pick actual W2 frames by time, before inspecting any frame fluxes."""
from common import DATA, OUT
from irdata import infrared, get
import pandas as pd
import numpy as np

IMAGES=DATA/"neoimg"
BASE="https://nasa-irsa-wise.s3.us-west-2.amazonaws.com/wise/neowiser/images/p1bm_frm/"


def plan():
    a,b=[infrared(x) for x in [5360,4877]]
    q=a[(a.mjd>58300)&(a.qual_frame>0)&(a.moon_masked=='00')&(a.qi_fact>=.5)&(a.saa_sep>5)]
    j=q.merge(b[["scan_id","frame_num"]],on=["scan_id","frame_num"],validate="one_to_one")
    j=j.sort_values("mjd")
    parts=[]
    for i,(_,x) in enumerate(j.groupby((j.mjd.diff()>25).cumsum())):
        assert len(x)>=4
        indices=np.floor((np.arange(4)+.5)*len(x)/4).astype(int)
        parts.append(x.iloc[indices][["mjd","scan_id","frame_num"]].assign(visit=i))
    d=pd.concat(parts,ignore_index=True)
    assert len(d)==48
    d.to_csv(OUT/"w2manifest.csv",index=False,float_format="%.8f")
    return d


def path(row):
    name=f"{row.scan_id}{row.frame_num:03d}-w2-int-1b.fits"
    url=BASE+f"{row.scan_id[-2:]}/{row.scan_id}/{row.frame_num:03d}/"+name
    return IMAGES/name,url


def fetch():
    IMAGES.mkdir(exist_ok=True)
    for row in plan().itertuples():
        target,url=path(row)
        get("neoimg/"+target.name,url,b"SIMPLE",pause=6)


if __name__=="__main__":
    fetch()
