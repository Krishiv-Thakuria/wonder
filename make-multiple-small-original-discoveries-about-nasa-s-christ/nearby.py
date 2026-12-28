"""Can a second strong long-term variable 22 arcsec away explain V366 Mon?"""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.stats import spearmanr
from common import OUT,members
from seasons import sample,field
from remeasure import image_photometry
from withheld import images
from exposures import fetch
from blink import write_csv

KEYS=[5988,6029]


def paired(df):
    rows=[]
    for (band,radius,north),d in df.groupby(["band","radius","north"]):
        x=d.pivot(index="night",columns="seq",values="mag").dropna()
        early=x[x.index<"2025-11"]
        late=x[x.index>="2025-11"]
        contrasts=early[5988]-early[6029]
        years=d.drop_duplicates("night").set_index("night").year
        sign={}
        for seq in KEYS:
            high=x.loc[years.reindex(x.index).isin([2019,2022,2023]),seq].median()
            low=x.loc[years.reindex(x.index).isin([2018,2021,2024]),seq].median()
            sign["bright_gain_"+str(seq)]=low-high
        rows.append(dict(band=band,radius=radius,north=north,n=len(x),
                         rho=spearmanr(x[5988],x[6029]).statistic,
                         early_relative_span=np.ptp(contrasts.values),
                         late_relative_span=np.ptp((late[5988]-late[6029]).values),
                         **sign))
    return write_csv(rows,"nearby_summary")


def catalog(h):
    rows=[]
    for band in [1,2]:
        d=h[(h.filterid==band)&h.seq.isin(KEYS)]
        x=d.pivot(index="night",columns="seq",values="mag").dropna()
        for year in [0]+list(range(2018,2025)):
            y=x if year==0 else x.loc[x.index.isin(d[d.year==year].night)]
            rows.append(dict(band=band,year=year,n=len(y),rho=spearmanr(y[5988],y[6029]).statistic,
                             relative_med=(y[5988]-y[6029]).median()))
    return write_csv(rows,"nearby_nights")


def main():
    fetch()
    recent=images()
    z=pd.concat([pd.read_csv(OUT/"exposures.csv"),recent],ignore_index=True)
    assert len(z)==44
    h,_=sample()
    field()
    m=members().loc[KEYS]
    c=SkyCoord(m.ra.to_numpy(),m.dec.to_numpy(),unit="deg")
    print("Separation",c[0].separation(c[1]).arcsec)
    both,_=image_photometry(z,h,KEYS)
    write_csv(both,"neighbor_pair")
    print(catalog(h).query("year==0").round(3).to_string(index=False))
    print(paired(both).round(3).to_string(index=False))
    d=both[(~both.north)&(both.radius==2.5)]
    print(d.groupby(["band","year","seq"]).mag.median().unstack().round(3))
    from nearbyplot import render
    render(z,d,h,m)


if __name__=="__main__":
    main()
