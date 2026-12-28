"""Run the fixed V366 Mon template backwards using Gaia and Pan-STARRS.

Different passbands require different brightness offsets. Use centered residuals
and ranks, without fitting amplitude, period or phase to either external survey.
"""
import io
import zipfile
from urllib.parse import urlencode
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.table import Table
from scipy.stats import rankdata

from common import get, members
from blink import write_csv
from colors import rho
from forecast import SEQ, training, fit
from seasons import sample
from resolved import LINK

ID="3326685404658300672"
PS="119311003119038869"
MID=Time("2018-07-01").mjd


def gaia():
    # Its DR4 position is in results/optical_ids.csv.
    options=dict(ID=ID,RELEASE="Gaia DR4",RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
                 DATA_STRUCTURE="DATAMODEL_STANDARD",FORMAT="votable",USE_ZIP_ALWAYS="true")
    path=get("gaia"+ID+".zip",LINK+urlencode(options),b"PK",pause=7)
    with zipfile.ZipFile(path) as z:
        name,=[s for s in z.namelist() if ID in s and s.endswith(".xml")]
        d=Table.read(io.BytesIO(z.read(name)),format="votable").to_pandas()
    af=np.array([np.bitwise_or.reduce(np.asarray(a[1:10])) for a in d.phot_ccd_proc_flags])
    good=(af==0)&(d.g_n_obs>=7)&(d.g_flux_over_error>20)&((d.transit_acq_flags&16)!=0)&np.isfinite(d.g_mag)
    q=d[good].sort_values("g_obs_time")
    t=Time(q.g_obs_time.to_numpy()+2455197.5,format="jd",scale="tcb").tdb.mjd
    return pd.DataFrame(dict(t=t,mag=q.g_mag.astype(float).to_numpy(),band="Gaia G"))


def ps1():
    s=members().loc[SEQ]
    assert s.PS1==PS
    base="https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv?objID="
    d=pd.read_csv(get("ps5988",base+PS,b"objID"),dtype={"objID":str})
    sep=3600*np.hypot((d.ra-s.ra)*np.cos(np.deg2rad(s.dec)),d.dec-s.dec)
    good=((sep<.75)&(d.psfFlux>0)&(d.psfFluxErr>0)&(d.psfFlux/d.psfFluxErr>20)&
          (d.psfQfPerfect>.95)&(d.psfChiSq.between(.1,4)))
    q=d[good].copy()
    assert (q.objID==PS).all()
    t=Time(q.obsTime.to_numpy(),format="mjd",scale="tai").utc.mjd
    return pd.DataFrame(dict(t=t,mag=-2.5*np.log10(q.psfFlux.to_numpy()/3631.),
                             band=["PS1 "+"grizy"[i-1] for i in q.filterID]))


def bin_data(d):
    # Same visit for data separated by less than one day in a given band.
    q=d.sort_values("t")
    return q.groupby((q.t.diff()>1).cumsum()).agg(t=("t","median"),mag=("mag","median"),
                                                   n=("t","size"),band=("band","first")).reset_index(drop=True)


def check(d,model,period,label):
    t=d.t.to_numpy()
    y=d.mag.to_numpy()
    pred=model.model(t,1/period)
    d=d.assign(subset=label,model_r=pred,delta_obs=y-np.median(y),delta_model=pred-np.median(pred))
    err=abs(d.delta_obs-d.delta_model)
    report=dict(band=d.band.iloc[0],subset=label,t0=min(t),t1=max(t),visits=len(d),measurements=d.n.sum(),
                rho=rho(y,pred),centered_mae=err.mean(),flat_mae=abs(d.delta_obs).mean())
    if len(d)>=5:
        # Keep the entire chronology and test all trial phase shifts on the same fixed period.
        # Tests the quality of alignment, not whether the underlying time scale is unique.
        phases=np.arange(0,int(period))
        shifted=model.model((t[None,:]+phases[:,None]).ravel(),1/period).reshape(-1,len(t))
        centered=shifted-np.median(shifted,axis=1,keepdims=True)
        errors=abs(centered-d.delta_obs.to_numpy()).mean(axis=1)
        report.update(phase_count=len(phases),phase_as_good=int((errors<=errors[0]+1e-9).sum()),
                      phase_tail=(errors<=errors[0]+1e-9).mean())
    return d,report


def main():
    h,_=sample()
    ls,p,_=fit(training(h,2))
    rows,stats=[],[]
    q=bin_data(gaia())
    for label,df in [("earlier",q[q.t<MID]),("overlap",q[q.t>=MID])]:
        d,s=check(df,ls,p,label)
        rows.append(d)
        stats.append(s)
    for band,subset in ps1().groupby("band"):
        d,s=check(bin_data(subset),ls,p,"earlier")
        rows.append(d)
        stats.append(s)
    old=pd.concat(rows,ignore_index=True)
    old["date"]=Time(old.t.to_numpy(),format="mjd").isot.astype(str)
    old["date"]=old.date.str[:10]
    write_csv(old,"prior_visits")
    print(write_csv(stats,"prior_test").round(3).to_string(index=False))
    q=old[old.band.str.startswith("PS1")]
    print("Pooled PS1 by band, centered:",rho(q.delta_obs,q.delta_model),
          abs(q.delta_obs-q.delta_model).mean(),abs(q.delta_obs).mean())


if __name__=="__main__":
    main()
