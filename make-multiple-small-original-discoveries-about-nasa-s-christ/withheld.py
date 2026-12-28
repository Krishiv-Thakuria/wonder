"""Score the frozen V366 Mon forecast on the full set of preselected ZTF CCD frames."""
import numpy as np
import pandas as pd
from common import get, OUT
from blink import write_csv
from exposures import IMAGE_DIR, url
from remeasure import image_photometry
from seasons import sample, rank, field
from forecast import SEQ


def images():
    IMAGE_DIR.mkdir(exist_ok=True)
    z=pd.read_csv(OUT/"forecast.csv")
    assert len(z)==16 and (z.obsjd>2460979).all()
    for row in z.itertuples():
        u=url(row)
        get("images/"+u.rsplit("/",1)[1],u,b"SIMPLE",pause=12)
    return z


def main():
    z=images()
    h,a=sample()
    field()
    best=rank(a).head(5)
    df,cutouts=image_photometry(z,h,best.seq.values)
    write_csv(df.drop(columns=["catalog_night"]),"late_images")
    c=df[(df.seq==SEQ)&~df.north].merge(z[["night","fid","pred","constant","last_season","obsjd"]],
                 left_on=["night","band"],right_on=["night","fid"],validate="many_to_one")
    for col in ["pred","constant","last_season"]:
        c["abs_"+col]=abs(c.mag-c[col])
    write_csv(c.drop(columns=["catalog_night","fid"]),"withheld")
    print(c[c.radius==2.5][["night","band","mag","pred","abs_pred","abs_constant","abs_last_season","approx_snr"]].round(3).to_string(index=False))
    summary=[]
    for (band,radius),g in c.groupby(["band","radius"]):
        n=g.mag.count()
        err=g.abs_pred.mean()
        base=g.abs_constant.mean()
        persist=g.abs_last_season.mean()
        passed=n>=(7 if band==2 else 5) and err<min(base,persist,.50)
        summary.append(dict(band=band,radius=radius,n=n,missing=len(g)-n,
                            forecast_mae=err,median_mae=base,persist_mae=persist,
                            pass_band=passed,late_mag=g.mag[g.night>="2026-08"].median()))
    out=write_csv(summary,"loss")
    print(out.round(4).to_string(index=False))
    print("Overall extrapolation passed:",out[out.radius==2.5].pass_band.all())
    print("Other stars and withheld fall brightness")
    print(df[(df.radius==2.5)&~df.north].groupby(["seq","band","year"]).mag.agg(["size","median","min","max"]).round(3))


if __name__=="__main__":
    main()
