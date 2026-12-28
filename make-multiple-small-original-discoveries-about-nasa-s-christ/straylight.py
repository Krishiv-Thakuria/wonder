"""Secondary audit of earlier sector 111 data at Mon-6975.

Do not mix these flagged cadences with the primary analysis.
"""
import io
import json
import zipfile
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd
from common import DATA,tess,get
from ground import ROOT
from blink import lc,bin_time,localize,write_csv,contrast
from train import DIPS,PERIOD,position
from checks import check

CENTERS=[DIPS[6975][0]-PERIOD*i for i in (2,1)]


def earlier():
    pos=position(6975)
    clean=tess(6975,111,pos)
    with zipfile.ZipFile(DATA/"mon6975_111.zip") as z:
        path,=[s for s in z.namelist() if s.endswith(".fits")]
        with fits.open(io.BytesIO(z.read(path))) as h:
            w=WCS(h[2].header)
            x,y=map(float,w.world_to_pixel_values(*pos))
            d=h[1].data
            a=d["FLUX"].astype(float)
            t=d["TIME"].astype(float)
            q=d["QUALITY"].astype(int)
            use=(q==2048)&(t<4377.92)&np.isfinite(a).all((1,2))&np.isfinite(t)
            a,t=a[use],t[use]
    yy,xx=np.indices(a.shape[1:])
    r=np.hypot(xx-x,yy-y)
    # Use the clean sector's faintest pixels to define the mask.
    template=np.median(clean[1]+clean[-1][:,None,None],axis=0)
    mask=(template<np.percentile(template,30))&(r>2.3)
    sky=np.median(a[:,mask],axis=1)
    return (t,a-sky[:,None,None],r,x,y,w,sky),clean


def cut(cube,lim):
    t,a,r,x,y,w,sky=cube
    k=sky<lim
    return t[k],a[k],r,x,y,w,sky[k]


def test_phase(cube):
    # Compare both fixed contrasts with the same pair shifted together.
    t,a,r,x,y,_,_=cube
    u=a[:,round(y),round(x)]
    rows=[]
    for j in range(-70,70):
        row=dict(shift_days=j*.02)
        for i,c in enumerate(CENTERS):
            center=c+j*.02
            try:
                delta,ref,_=contrast(t,u,center,center-.55,center+.55,.095)
                row["pct"+str(i+1)]=100*delta/ref
            except AssertionError:
                pass
        rows.append(row)
    df=write_csv(rows,"early_shifts")
    valid=df.dropna().copy()
    weakest=valid[["pct1","pct2"]].min(axis=1)
    print("Joint shifts with both contrasts as strong as the weaker observed event",
          (weakest>=weakest[valid.shift_days==0].item()).sum(),"/",len(weakest))


def main():
    flagged,clean=earlier()
    print("Flagged and clean",len(flagged[0]),len(clean[0]),np.percentile(flagged[-1],[0,50,100]),
          np.percentile(clean[-1],[0,50,100]))
    table=[]
    diffs=[]
    for lim in [220.,250.,350.,np.inf]:
        c=cut(flagged,lim)
        for i,t in enumerate(CENTERS):
            event=(f"early-{i+1}",111,t,t-.55,t+.55,.095)
            try:
                result,diff=localize(c,event)
                tests=check(c,event)
            except AssertionError:
                print("Insufficient data",lim,i)
                continue
            table.append({**result,**tests,"max_sky":lim,"usable":len(c[0])})
            if lim==250:
                diffs.append(diff)
    df=write_csv(table,"early_check")
    print(df[["event","max_sky","usable","in_points","pre_points","post_points","peak_x","peak_y",
              "dx","dy","core_pct","min_pct","max_pct","original_loss","after_regression",
              "max_peer_loss_pct","sky_delta_e_s"]].round(3).to_string(index=False))
    test_phase(cut(flagged,250))
    from earlyplot import plot
    plot(flagged,clean,diffs)
    ra,dec=position(6975)
    f=get("ac6975",ROOT+f"/stars/cone?dec={dec}&r=6&ra={ra}",b"{",pause=5)
    print("ASAS-SN entries within 6 arcsec",len(json.loads(f.read_text())["rows"]))


if __name__=="__main__":
    main()
