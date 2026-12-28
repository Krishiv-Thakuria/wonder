"""Independent aperture photometry on NEOWISE Level 1b images in W2.

Apply fixed sky apertures even in frames with rejected profile-fit photometry.
Measure the local background, and track nearby stars on those same images.
"""
import argparse
import warnings

import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.table import Table
from urllib.parse import urlencode

from irframes import fetch, path, plan
from irdata import get, IRSA
from common import OUT, members
from tile import xyz
from blink import write_csv

# Small circle first, then a larger one and a displaced sky ring.
SETTINGS=[(2.2,5,8,1.05),(3.4,5,8,1.05),(2.2,7,11,1.05),
          (2.2,5,8,1.40),(2.2,5,8,0)]
STARS=[5360,4877]


def catalogs(k):
    s=members().loc[k]
    args=dict(catalog="allwise_p3as_psd",spatial="Cone",objstr=f"{s.ra} +{s.dec}",
              radius=240,radunits="arcsec",outfmt=1,
              selcols="designation,ra,dec,w1mpro,w2mpro,cc_flags,nb,w1rchi2,w2rchi2,ext_flg,ph_qual")
    p=get(f"allwise{k}.tbl",IRSA+urlencode(args),b"\\",pause=8)
    d=Table.read(p,format="ascii.ipac").to_pandas().sort_values("dist").reset_index(drop=True)
    assert d.dist[0]<1
    q=xyz(d.ra,d.dec)
    d["sep"]=cKDTree(q).query(q,k=2)[0][:,1]*206265
    # Within 225 arcsec, so the isolation check is complete out to 12 arcsec.
    good=((d.nb==1)&d.w2mpro.between(8.5,12.8)&(d.w2rchi2<2.5)&(d.sep>12)&
          (d.dist<225)&(d.cc_flags.str[1]=="0")&(d.ph_qual.str[1]=="A"))
    d.loc[0,["ra","dec"]]=[s.ra,s.dec]
    return d[good|(d.index==0)].copy()


def aperture(im,u,v,settings):
    if not (13<u<im.shape[1]-14 and 13<v<im.shape[0]-14):
        return None
    i,j=round(u),round(v)
    yy,xx=np.mgrid[-12:13,-12:13]
    dx,dy=xx+i-u,yy+j-v
    rr=np.hypot(dx,dy)
    a=im[j-12:j+13,i-12:i+13].astype(float)
    rad,lo,hi,sigma=settings
    sky=a[(rr>lo)&(rr<hi)]
    sky=sky[np.isfinite(sky)]
    if len(sky)<50:
        return None
    bg=np.median(sky)
    rms=1.4826*np.median(abs(sky-bg))
    wt=(rad+.5-rr).clip(0,1)
    valid=np.isfinite(a)
    # L1b includes masked pixels. Account for missing light in proportion
    # to a circular core template. Reject if >30% of its weight is missing.
    # The final extraction requires all pixels in the aperture to be usable.
    if sigma==0:
        if not valid[wt>0].all():
            return None
        fraction=1.
    else:
        core=wt*np.exp(-.5*(rr/sigma)**2)
        fraction=np.sum(core[valid])/np.sum(core)
        if fraction<.7:
            return None
    fl=np.sum((a[valid]-bg)*wt[valid])/fraction
    if fl<=0:
        return None
    noise=rms*np.sqrt(np.sum(wt**2)+np.sum(wt)**2*1.57/len(sky))
    return -2.5*np.log10(fl),bg,noise/fl,fraction


def postage(im,w,star,bg,zp):
    # 1.375 arcsec/pixel, twice the native sampling. No extra angular resolution.
    yy,xx=np.mgrid[-32:33,-32:33]*1.375
    x,y=w.world_to_pixel_values(star.ra-xx/(3600*np.cos(np.deg2rad(star.dec))),star.dec+yy/3600)
    i,j=int(round(x[32,32])),int(round(y[32,32]))
    # Normalize interpolation weights over valid pixels only.
    a=im[j-28:j+29,i-28:i+29]
    if a.shape!=(57,57):
        return np.full(x.shape,np.nan)
    coords=[y-j+28,x-i+28]
    values=map_coordinates(np.nan_to_num(a-bg),coords,order=1)
    weights=map_coordinates(np.isfinite(a).astype(float),coords,order=1)
    return values/np.where(weights>.5,weights,np.nan)*10**(.4*(20-zp))


def measurements(rows,stars=STARS):
    fields={k:catalogs(k) for k in stars}
    summaries,raw,images=[],[],{}
    for k,d in fields.items():
        print(k,len(d)-1,"comparison stars",d.iloc[0].designation,d.iloc[0].cc_flags)
    for row in rows.itertuples():
        im,h=fits.getdata(path(row)[0],header=True)
        assert (int(h["BAND"])==2 and str(h["SCAN"])==row.scan_id and abs(h["MJD_OBS"]-row.mjd)<2e-6)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",FITSFixedWarning)
            w=WCS(h)
        for k,d in fields.items():
            x,y=w.world_to_pixel_values(d.ra.to_numpy(),d.dec.to_numpy())
            for cfg,setting in enumerate(SETTINGS):
                readings=[]
                for i,u,v in zip(d.index,x,y):
                    p=aperture(im,u,v,setting)
                    if p is not None:
                        readings.append(dict(idx=i,mag=p[0],bg=p[1],relnoise=p[2],coverage=p[3]))
                if not readings:
                    continue
                phot=pd.DataFrame(readings).set_index("idx").join(d[["designation","w2mpro","dist"]])
                if 0 not in phot.index:
                    continue
                # A star is a reference by its AllWISE properties, never by observed constancy.
                ref=phot[phot.index!=0]
                offsets=ref.w2mpro-ref.mag
                if len(offsets)<5:
                    continue
                zp=offsets.median()
                star=phot.loc[0]
                meta=dict(seq=k,visit=row.visit,mjd=row.mjd,config=cfg,nref=len(ref))
                summaries.append(dict(**meta,header_mag=star.mag+h["MAGZP"],diff_mag=star.mag+zp,
                                      zp_offset=zp-h["MAGZP"],sky=star.bg,sky_noise_fraction=star.relnoise,coverage=star.coverage,
                                      zp_mad=np.median(abs(offsets-zp)),x=x[0],y=y[0]))
                if cfg==0:
                    images.setdefault((k,row.visit),[]).append(postage(im,w,d.loc[0],star.bg,zp))
                    for i,r in ref.iterrows():
                        raw.append(dict(seq=k,visit=row.visit,star=r.designation,
                                        mag=r.mag+zp,distance=r.dist,reference=r.w2mpro))
    return pd.DataFrame(summaries),pd.DataFrame(raw),images


def contrasts(results,raw):
    tests=[]
    d=raw.groupby(["seq","star","visit"]).mag.median().unstack()
    for k in STARS:
        for i,j in ([(2,6),(1,5),(3,7)] if k==5360 else [(4,8),(5,9)]):
            for cfg in range(len(SETTINGS)):
                x=results[(results.seq==k)&(results.config==cfg)]
                a,b=x[x.visit==i],x[x.visit==j]
                if a.empty or b.empty:
                    continue
                delta=b.diff_mag.median()-a.diff_mag.median()
                r=dict(seq=k,config=cfg,early=i,late=j,n0=len(a),n1=len(b),delta=delta,
                       flux_ratio=10**(-.4*delta),min_sep=a.diff_mag.min()-b.diff_mag.max(),
                       header_delta=b.header_mag.median()-a.header_mag.median())
                if cfg==0:
                    dif=(d.loc[k,j]-d.loc[k,i]).dropna()
                    r.update(n_controls=len(dif),n_as_large=(abs(dif)>=abs(delta)).sum(),
                             median_abs_control=abs(dif).median(),max_abs_control=abs(dif).max())
                tests.append(r)
    return pd.DataFrame(tests)


def main(partial=False):
    if not partial:
        fetch()
    grid=plan()
    ready=grid[[path(z)[0].is_file() for z in grid.itertuples()]]
    print(len(ready),"complete frames")
    df,refs,imgs=measurements(ready)
    print(df[df.config==0].groupby(["seq","visit"]).agg(n=("diff_mag","size"),nref=("nref","min"),
          cal=("diff_mag","median"),raw=("header_mag","median"),scatter=("diff_mag","std")).round(3))
    table=contrasts(df,refs)
    print(table.round(3).to_string(index=False))
    if not partial:
        assert len(ready)==48
        write_csv(df,"w2_frames")
        write_csv(table,"w2_contrasts")
        ctrl=refs.groupby(["seq","visit","star"],as_index=False).agg(
            median=("mag","median"),n=("mag","size"),distance=("distance","first"),ref=("reference","first"))
        write_csv(ctrl,"w2_controls")
    return df,refs,imgs


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--partial",action="store_true")
    main(parser.parse_args().partial)
