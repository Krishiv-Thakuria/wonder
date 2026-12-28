"""Freeze a trial extrapolation for V366 Mon before aperture photometry on new images."""
import numpy as np
import pandas as pd
from astropy.timeseries import LombScargle
from astropy.table import Table
from urllib.parse import urlencode
from common import get, OUT
from seasons import sample
from blink import write_csv

TRIALS=np.arange(500,1601,dtype=float)
SEQ=5988


def training(h,band,seq=SEQ,width=25):
    y=h[(h.seq==seq)&(h.filterid==band)]
    return y.groupby(np.floor((y.t-58000)/width))[["t","mag"]].median()


def fit(points):
    ls=LombScargle(points.t.to_numpy(),points.mag.to_numpy())
    powers=ls.power(1/TRIALS)
    peak=powers.argmax()
    return ls,TRIALS[peak],powers[peak]


def future():
    # These are metadata only. Do not use individual star measurements to choose dates.
    args={"POS":"100.25,9.6","WHERE":"field=513 AND ccdid=2 AND qid=2"}
    url="https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?"+urlencode(args)
    q=Table.read(get("imeta2",url,b"\\"),format="ascii.ipac").to_pandas()
    q=q[(q.fid<=2)&(q.infobits==0)&(q.exptime==30)&(q.seeing<3)&(q.maglimit>19.8)&
        (q.obsdate>="2025-11-01")&(q.obsdate<"2026-10-27")].copy()
    q["night"]=q.obsdate.str[:10]
    q["month"]=q.obsdate.str[:7]
    q["season"]=q.obsdate.str[:4].astype(int)-(q.obsdate.str[5:7].astype(int)<7)
    q["penalty"]=q.seeing-.6*(q.maglimit-20)+.3*q.airmass
    choice=q.sort_values(["penalty","filefracday"]).drop_duplicates(["month","fid"])
    return choice[["season","month","night","fid","filtercode","filefracday","seeing","maglimit",
                   "airmass","obsjd"]].sort_values(["fid","month"]).reset_index(drop=True)


def main():
    h,a=sample()
    z=future()
    for band in [1,2]:
        points=training(h,band)
        ls,period,power=fit(points)
        keep=z.fid==band
        t=z.loc[keep,"obsjd"].to_numpy()-2400000.5
        z.loc[keep,"days"]=period
        z.loc[keep,"pred"]=ls.model(t,1/period)
        z.loc[keep,"constant"]=points.mag.median()
        z.loc[keep,"last_season"]=a[(a.seq==SEQ)&(a.band==band)&(a.year==2024)].med.item()
        print(band,len(points),period,power)
    print(write_csv(z,"forecast")[["night","fid","pred","constant","last_season"]].round(3))


if __name__=="__main__":
    main()
