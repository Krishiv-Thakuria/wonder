"""Score the frozen Mon-21 image test. See PHASE_TEST.md."""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from common import OUT,members,POSITIONS
from remeasure import measure,stamp
from tile import xyz
from seasons import field,sample
from localgaia import survey
from phaseframes import MANIFEST,IMAGE_DIR,fetch,image_url
from blink import write_csv

ID="3326929672332619136"


def standards():
    q=field()
    f=q[(q.band==1)&(q.rc==22)]
    ref=f.groupby("objectid").agg(ra=("ra","first"),dec=("dec","first"),mag=("med","median"),
                                  seasons=("med","size"),scatter=("med","std"))
    m=members()
    near=cKDTree(xyz(m.ra,m.dec)).query(xyz(ref.ra,ref.dec))[0]*206265
    k=(near>8)&ref.mag.between(15,17.25)&(ref.seasons==7)&(ref.scatter<.04)
    return ref[k].sort_index()


def neighbors():
    g=survey().set_index("source_id")
    ra,dec=POSITIONS[21]
    g["distance"]=np.hypot((g.ra-ra)*np.cos(np.deg2rad(dec)),g.dec-dec)*60
    q=g[(g.distance<=12)&(g.phot_g_mean_mag.between(13.9,16.1))].copy()
    q["second"]=cKDTree(xyz(g.ra,g.dec)).query(xyz(q.ra,q.dec),k=2)[0][:,1]*206265
    # The brightest Gaia object within 9 arcmin has G=4.59. Track stars at similar radii.
    bright=g[g.distance<9].nsmallest(1,"phot_g_mean_mag").iloc[0]
    q["radius_from_bright"]=60*np.hypot((q.ra-bright.ra)*np.cos(np.deg2rad(dec)),q.dec-bright.dec)
    q=q[((q.second>6)&(q.distance>.5))|(q.index==ID)].copy()
    q.loc[ID,["ra","dec"]]=[ra,dec]
    return q.sort_index()


def analyze(z,ref,stars):
    rows=[]
    pictures={}
    for r in z.itertuples():
        file=IMAGE_DIR/image_url(r).split("/")[-1]
        img,h=fits.getdata(file,header=True)
        assert h["FILTER"]=="ZTF_g" and h["CCDID"]==6 and h["QID"]==3 and h["STATUS"]==1
        assert abs(h["OBSJD"]-r.obsjd)<.0001
        w=WCS(h)
        x,y=w.world_to_pixel_values(*POSITIONS[21])
        i,j=round(float(x)),round(float(y))
        peak=img[j-4:j+5,i-4:i+5].max()
        for radius in [2.5,3.5]:
            a=measure(img,w,ref,radius)
            zp=(ref.mag-a.raw)[a.snr>30].dropna()
            assert len(zp)>=50
            v=measure(img,w,stars,radius)
            v["mag"]=v.raw+zp.median()
            v["flux"]=3631000*10**(-.4*v.mag)
            v["source_id"]=v.index
            v["date"]=r.date
            v["group"]=r.group
            v["year"]=r.year
            v["model"]=r.model_mjy
            v["radius"]=radius
            v["seeing"]=h["SEEING"]
            v["n_cal"]=len(zp)
            v["zero"]=zp.median()
            v["zp_mad"]=(zp-zp.median()).abs().median()
            v["target_peak_over_sat"]=peak/h["SATURATE"]
            rows.append(v)
            if radius==2.5 and np.isfinite(v.loc[ID,"mag"]):
                pictures[r.date]=stamp(img,w,*POSITIONS[21],v.loc[ID,"bg"],zp.median(),h["SEEING"])
    return pd.concat(rows,ignore_index=True),pictures


def summaries(df,stars):
    results=[]
    peer=[]
    for (year,r),a in df.groupby(["year","radius"]):
        high=a[a.group=="high"]
        low=a[a.group=="low"]
        g=high.groupby("source_id").flux
        l=low.groupby("source_id").flux
        usable=(g.count()>=5)&(l.count()>=5)
        delta=(g.median()-l.median())[usable]
        x=high[high.source_id==ID]
        y=low[low.source_id==ID]
        u=x.flux.dropna().values
        v=y.flux.dropna().values
        target=delta.get(ID,np.nan)
        comps=delta.drop(ID,errors="ignore")
        same=comps[stars.loc[comps.index].radius_from_bright.between(5,7)]
        pairs=u[:,None]-v[None,:]
        jack=[]
        if min(len(u),len(v))>=5:
            for i in range(len(u)):
                jack.append(np.median(np.delete(u,i))-np.median(v))
            for i in range(len(v)):
                jack.append(np.median(u)-np.median(np.delete(v,i)))
        results.append(dict(year=year,radius=r,high=len(u),low=len(v),pred=x.model.median()-y.model.median(),
                            diff=target,high_mag=x.mag.median(),low_mag=y.mag.median(),
                            high_seeing=x.seeing.median(),low_seeing=y.seeing.median(),
                            winning=(pairs>0).sum(),pairs=pairs.size,
                            min_omit=min(jack,default=np.nan),max_omit=max(jack,default=np.nan),
                            n_control=len(comps),control_med=comps.median(),as_large=(comps.abs()>=abs(target)).sum(),
                            n_ring=len(same),ring_med=same.median(),ring_as_large=(same.abs()>=abs(target)).sum()))
        for k,value in comps.items():
            peer.append(dict(year=year,radius=r,source_id=k,distance=stars.loc[k,"distance"],
                             ring_distance=stars.loc[k,"radius_from_bright"],delta=value))
    return pd.DataFrame(results),pd.DataFrame(peer)


def decide(g):
    q=g.set_index("year")
    if len(q)!=3 or min(q.high.min(),q.low.min())<5:
        return "incomplete"
    low=min(q.loc[2019,"diff"],q.loc[2025,"diff"])
    passed=(low>.18 and abs(q.loc[2023,"diff"])<.5*low and q.loc[2025,"winning"]>=30)
    return "pass" if passed else "fail"


def main():
    sample()
    fetch()
    z=pd.read_csv(MANIFEST)
    assert len(z)==36 and z.date.is_unique
    stars=neighbors()
    df,pictures=analyze(z,standards(),stars)
    write_csv(df[df.source_id==ID],"phase_photometry")
    s,peer=summaries(df,stars)
    write_csv(s,"phase_scores")
    write_csv(peer,"phase_peers")
    print(s.round(4).to_string(index=False))
    for r,g in s.groupby("radius"):
        print(r,decide(g))
    from phaseplot import render
    render(df,pictures,s)


if __name__=="__main__":
    main()
