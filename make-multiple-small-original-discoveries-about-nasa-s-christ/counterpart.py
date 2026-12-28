"""Select nearby red exposures by metadata, and compare forced image photometry to W2."""
from astropy.table import Table
from urllib.parse import urlencode
import numpy as np
import pandas as pd
from common import get, OUT
from exposures import IMAGE_DIR, BASE, url
from blink import write_csv
from seasons import field, sample
from remeasure import image_photometry
from colors import rho


def selection():
    args={"POS":"100.25,9.6","WHERE":"field=513 AND ccdid=2 AND qid=2"}
    path=get("imeta2",BASE+"search/ztf/products/sci?"+urlencode(args),b"\\")
    q=Table.read(path,format="ascii.ipac").to_pandas()
    q=q[(q.fid==2)&(q.infobits==0)&(q.exptime==30)&(q.seeing<3)&(q.maglimit>19.8)].copy()
    q["night"]=q.obsdate.str[:10]
    q["penalty"]=q.seeing-.6*(q.maglimit-20)+.3*q.airmass
    v=pd.read_csv(OUT/"ir_matched.csv")
    v=v[v.seq==5360].sort_values("mjd").reset_index(drop=True)
    best=[]
    for i,s in v.iterrows():
        z=q[abs(q.obsjd-2400000.5-s.mjd)<10].sort_values(["penalty","filefracday"])
        if len(z):
            best.append(z.head(1).assign(visit=i,season=s.y,lag=z.obsjd-2400000.5-s.mjd))
    return pd.concat(best,ignore_index=True)[["visit","season","night","fid","filtercode","filefracday",
                                              "seeing","maglimit","airmass","obsjd","lag"]]


def fetch_red():
    IMAGE_DIR.mkdir(exist_ok=True)
    manifest=OUT/"red_manifest.csv"
    if not manifest.exists():
        selection().to_csv(manifest,index=False)
    d=pd.read_csv(manifest)
    for row in d.itertuples():
        u=url(row)
        get("images/"+u.rsplit("/",1)[1],u,b"SIMPLE",pause=10)
    return d


def main():
    manifest=fetch_red()
    h,a=sample()
    field()
    df,_=image_photometry(manifest,h,[5360,4877])
    df=df.merge(manifest[["night","visit","lag"]],on="night")
    w=pd.read_csv(OUT/"w2_frames.csv")
    w=w[w.config==0].groupby(["seq","visit"]).diff_mag.median().rename("image_w2")
    df=df.join(w,on=["seq","visit"])
    write_csv(df,"nearby_frames")
    print(df[(df.radius==2.5)&~df.north][["seq","visit","night","lag","mag","image_w2"]].round(3))
    tests=[]
    for (seq,rad,north),g in df.dropna(subset=["image_w2","mag"]).groupby(["seq","radius","north"]):
        c=g.set_index("visit").sort_index()
        x=c.mag.to_numpy()
        y=c.image_w2.to_numpy()
        loo=[rho(np.delete(x,k),np.delete(y,k)) for k in range(len(x))]
        tests.append(dict(seq=seq,radius=rad,north=north,n=len(g),spearman=rho(x,y),
                          shortest_lag=abs(c.lag).min(),longest_lag=abs(c.lag).max(),
                          loo_min=min(loo),loo_max=max(loo),dmag_red=c.mag[6]-c.mag[2],
                          dmag_w2=c.image_w2[6]-c.image_w2[2]))
    print(write_csv(tests,"nearby_tests").round(4).to_string(index=False))


if __name__=="__main__":
    main()
