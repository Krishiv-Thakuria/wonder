"""Which side of the Mon-6975 optical pair varies? Independent Gaia DR4 test.

This localizes the large historical G-band scatter, not individual unresolved
TESS dips. The G observations in each pair are effectively simultaneous.
"""
from urllib.parse import urlencode
import io
import zipfile

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy.time import Time
from scipy.stats import binomtest
from common import get
from blink import write_csv

SW = "3326922624292284800"
NE = "3326922628587360128"
TAP = "https://gea.esac.esa.int/tap-server/tap/sync?"
LINK = "https://gea.esac.esa.int/data-server/data?"


def source_pair():
    query = "SELECT TOP 5 * FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',99.97158,10.02047,0.002))"
    path = get("esa_source",TAP+urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query)))
    source = pd.read_csv(path,dtype={"source_id":str}).set_index("source_id").loc[[SW,NE]]
    points = SkyCoord(source.ra.to_numpy(),source.dec.to_numpy(),unit="deg")
    print("Separation", points[0].separation(points[1]).arcsec,"arcsec")
    columns = ["ra","dec","parallax","parallax_error","pmra","pmdec","phot_g_mean_mag",
               "unreliable_g_photometry","phot_variable_best_class","phot_variable_score"]
    write_csv(source[columns].reset_index(),"pair_sources")
    return source


def epoch_tables():
    options = dict(ID=SW+","+NE, RELEASE="Gaia DR4", RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
                   DATA_STRUCTURE="DATAMODEL_STANDARD", FORMAT="votable", USE_ZIP_ALWAYS="true")
    path = get("esaget",LINK+urlencode(options),b"PK",pause=5)
    with zipfile.ZipFile(path) as archive:
        for sid in [SW,NE]:
            name, = [s for s in archive.namelist() if sid in s and s.endswith(".xml")]
            t = Table.read(io.BytesIO(archive.read(name)),format="votable")
            df = t.to_pandas()
            # Gaia CCD array contains SM, nine AF samples, BP and RP.
            df["af"] = [int(np.bitwise_or.reduce(np.asarray(a[1:10]))) for a in df.phot_ccd_proc_flags]
            df["clean"] = (df.af==0) & (df.g_n_obs>=7) & (df.g_flux_over_error>20) & (
                (df.transit_acq_flags & 16)!=0) & np.isfinite(df.g_mag)
            yield df.dropna(subset=["g_obs_time"]).sort_values("g_obs_time").reset_index(drop=True)


def pair():
    a,b = epoch_tables()
    b = b.rename(columns={"g_obs_time":"t_ne"})
    pairs = pd.merge_asof(a,b,left_on="g_obs_time",right_on="t_ne",direction="nearest",
                          tolerance=.0001,suffixes=("_sw","_ne"))
    pairs = pairs.dropna(subset=["t_ne"])
    assert not pairs.t_ne.duplicated().any()
    pairs["bjd_tdb"] = Time(pairs.g_obs_time.to_numpy()+2455197.5,format="jd",scale="tcb").tdb.jd
    pairs["dt_s"] = (pairs.g_obs_time-pairs.t_ne)*86400
    pairs["keep"] = pairs.clean_sw & pairs.clean_ne
    cols = ["bjd_tdb","dt_s","g_mag_sw","g_mag_ne","g_n_obs_sw","g_n_obs_ne","af_sw","af_ne",
            "g_flux_over_error_sw","g_flux_over_error_ne","keep"]
    # Publish derived contrasts and diagnostics rather than raw archive epochs.
    summary = pairs[["bjd_tdb","dt_s","keep"]].copy()
    for side in ["sw","ne"]:
        col = "g_mag_"+side
        summary["delta_"+side] = pairs[col]-pairs.loc[pairs.keep,col].median()
        summary["af_clear_"+side] = pairs["af_"+side] == 0
    write_csv(summary, "paired_transits")
    return pairs[cols]


def mad(x):
    return np.median(abs(x-np.median(x)))


def evaluate(pairs, name, resamples=20000):
    """Visit-level dispersion ratio, joint bootstrap and leave-one-visit-out check."""
    q = pairs.sort_values("bjd_tdb")
    visits = q.groupby((q.bjd_tdb.diff()>1).cumsum())[["g_mag_sw","g_mag_ne"]].median()
    x,y = visits.to_numpy(dtype=float).T
    ratio = mad(x)/mad(y)
    loo = [mad(np.delete(x,i))/mad(np.delete(y,i)) for i in range(len(x))]
    rng = np.random.default_rng(6975)
    ix = rng.integers(len(x),size=(resamples,len(x)))
    def dispersions(a):
        return np.median(abs(a[ix]-np.median(a[ix],axis=1,keepdims=True)),axis=1)
    num,den = dispersions(x),dispersions(y)
    ci = np.percentile(num[den>0]/den[den>0],[2.5,97.5])
    # Differences from a leave-one-out median. Visits are correlated and the
    # medians share data, so this is a direction count only.
    count = sum(abs(x[i]-np.median(np.delete(x,i)))>abs(y[i]-np.median(np.delete(y,i)))
                for i in range(len(x)))
    # Non-overlapping changes between adjacent time-ordered visit pairs.
    last = 2*(len(x)//2)
    dif_x = np.abs(x[1:last:2]-x[:last:2])
    dif_y = np.abs(y[1:last:2]-y[:last:2])
    wins = int((dif_x>dif_y).sum())
    sign_p = binomtest(wins, len(dif_x)).pvalue
    summary = dict(sw_larger_steps=wins, disjoint_steps=len(dif_x), two_sided=sign_p, sample=name,pairs=len(q),visits=len(x),sw_mad=mad(x),ne_mad=mad(y),
                   ratio=ratio,low=ci[0],high=ci[1],loo_min=min(loo),larger_sw=count)
    print(name,summary)
    return summary


def main():
    source_pair()
    q = pair()
    good = q[q.keep]
    z = good.loc[good.g_mag_sw.idxmax()]
    when = Time(z.bjd_tdb,format="jd",scale="tdb").isot
    print("Deepest clean sample",when,z.g_mag_sw,z.g_mag_ne)
    print("Paired medians",good.g_mag_sw.median(),good.g_mag_ne.median())
    write_csv([evaluate(good,"clean"),evaluate(good[(good.g_n_obs_sw==9)&(good.g_n_obs_ne==9)],"nine"),
               evaluate(q.dropna(subset=["g_mag_sw","g_mag_ne"]),"all finite")],"resolved")


if __name__ == "__main__":
    main()
