"""Sky crossmatch to test whether the candidate stars share their neighbors' astrometry."""
from urllib.parse import urlencode
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from common import get, members
from resolved import TAP
from tile import xyz
from blink import write_csv

COLUMNS=("source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,tentative_parallax_bias,"
         "pmra,pmdec,pmra_error,pmdec_error,ruwe,visibility_periods_used,astrometric_params,"
         "unreliable_astrometry,ipd_frac_multi_peak,phot_variable_best_class")


def survey():
    query=("SELECT "+COLUMNS+" FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<19.8 AND "
           "1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',100.25,9.75,0.56))")
    args=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",MAXREC=120000,QUERY=query)
    f=get("localgaia.csv",TAP+urlencode(args),pause=5)
    d=pd.read_csv(f,dtype={"source_id":str})
    assert 500<len(d)<120000
    return d


KEYS=[5254,6801,3522,4651,5249,5988,5360,4877,5106,6029,3807]


def matched():
    d=survey()
    m=members()
    distance,idx=cKDTree(xyz(d.ra,d.dec)).query(xyz(m.ra,m.dec))
    a=d.iloc[idx].set_index(m.index)
    a["dist_as"]=distance*206265
    a["Mon"]=m.Mon
    a=a[a.dist_as<.5].copy()
    print("Under 0.5 arcsec",len(a),"ambiguous",a.source_id.duplicated(keep=False).sum())
    a=a[~a.source_id.duplicated(keep=False)]
    a["adjusted"]=a.parallax-a.tentative_parallax_bias
    return a


def audit():
    a=matched()
    pool=a[(a.astrometric_params==95)&(a.unreliable_astrometry==False)&
           (a.visibility_periods_used>=12)&(a.ruwe<1.4)&(a.parallax_error<.15)&
           a.adjusted.notna()]
    print("Comparison sample",len(pool))
    keep=["Mon","source_id","dist_as","phot_g_mean_mag","parallax","parallax_error","tentative_parallax_bias",
          "adjusted","pmra","pmdec","pmra_error","pmdec_error","ruwe","unreliable_astrometry",
          "ipd_frac_multi_peak","astrometric_params","phot_variable_best_class"]
    targets=a.loc[KEYS]
    write_csv(targets[keep].reset_index(),"membership_ids")
    rows=[]
    for seq,r in targets.iterrows():
        sep=60*np.hypot((pool.ra-r.ra)*np.cos(np.deg2rad(r.dec)),pool.dec-r.dec)
        for name,subset in [("field",pool),("local",pool[sep<12]),
                             ("similar",pool[(sep<20)&(abs(pool.phot_g_mean_mag-r.phot_g_mean_mag)<=1)])]:
            x=subset[subset.index!=seq]
            m=x.adjusted.median()
            dm=(x.adjusted-m).abs().median()
            row=dict(seq=seq,Mon=r.Mon,comparison=name,n=len(x),reference_raw=x.parallax.median(),
                     reference_adjusted=m,mad=dm,pmra_med=x.pmra.median(),pmdec_med=x.pmdec.median(),
                     proper_motion_diff=np.hypot(r.pmra-x.pmra.median(),r.pmdec-x.pmdec.median()),
                     adjusted_residual=r.adjusted-m)
            if np.isfinite(r.adjusted):
                row.update(rank_percent=100*(x.adjusted<=r.adjusted).mean(),
                           error_units=(r.adjusted-m)/r.parallax_error)
            rows.append(row)
    t=write_csv(rows,"membership_check")
    print(t[t.comparison=="similar"].round(3).to_string(index=False))
    print(t[t.seq==5360].round(3).to_string(index=False))


if __name__=="__main__":
    audit()
