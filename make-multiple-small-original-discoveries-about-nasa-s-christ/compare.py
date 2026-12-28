"""Detector controls and cross-checks for the five largest two-season r gaps."""
from urllib.parse import urlencode
import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.spatial import cKDTree

from common import gaia, members, get, VIZ, asu
from seasons import sample, field, rank
from tile import records, xyz
from resolved import TAP
from blink import write_csv

# Retain the catalog batch used to check for changed DR4 identifiers.
BATCH = [4877,5249,5106,5645,5988,5360,4165,5809,6055,3952,4511,4451,6716,3951,5638,
         4953,4970,4651,4549,5004,5007,3171,5410,5254,6801,5998,6029,3013]


def associations():
    s=members().loc[BATCH]
    sql=("SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,ruwe,phot_g_mean_mag,"
         "phot_variable_best_class,unreliable_astrometry FROM gaiadr4.gaia_source WHERE " +
         " OR ".join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},0.001))"
                     for r in s.itertuples()))
    path=get("cone4.csv",TAP+urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=sql)))
    return pd.read_csv(path,dtype={"source_id":str})


def vsx():
    path=get("vsxfield",VIZ+"?-source=B/vsx/vsx&-c=100.2%20%2B9.7&-c.rd=1.1&-out.max=unlimited",b"#")
    return asu(path)


def names(seqs):
    m=members()
    sources=associations()
    v=vsx()
    rows=[]
    for seq in seqs:
        r=m.loc[seq]
        d=3600*np.hypot((sources.ra-r.ra)*np.cos(np.deg2rad(r.dec)),sources.dec-r.dec)
        g=sources.loc[d.idxmin()]
        assert d.min()<.5
        dv=3600*np.hypot((v.RAJ2000.astype(float)-r.ra)*.985,v.DEJ2000.astype(float)-r.dec)
        match=" / ".join(v.Name[dv<5].tolist())
        vv=v[dv<5]
        assert len(vv)<=1
        g3=gaia("s"+str(seq),r.ra,r.dec,90)
        assert g3.Source[0]==r.Gaia
        rows.append(dict(seq=seq,Mon=r.Mon,ra=r.ra,dec=r.dec,MASS=r["2MASS"],vsx=match,
                         vsx_oid="".join(vv.OID),vsx_class="".join(vv.Type),vsx_period="".join(vv.Period),
                         dr3=r.Gaia,dr4=g.source_id,d4_as=d.min(),plx4=g.parallax,e_plx4=g.parallax_error,
                         pmra=g.pmra,pmdec=g.pmdec,G=g.phot_g_mean_mag,dr4_class=g.phot_variable_best_class,
                         neighbor_as=g3.distance_as[1],neighbor_G=g3.Gmag[1]))
    return write_csv(rows,"optical_ids")


def controls(candidates,a):
    # Remove all sample-c stars within 5 arcsec. No cuts on observed scatter.
    f = field()
    m = members()
    objects = f.groupby("objectid").agg(ra=("ra","first"),dec=("dec","first"),mag=("med","median"),
                                        rc=("rc","first"),band=("band","first"))
    dist,_=cKDTree(xyz(m.ra,m.dec)).query(xyz(objects.ra,objects.dec))
    objects = objects[dist*206265>5]
    table = f.pivot(index="objectid",columns="year",values="med")
    report=[]
    for entry in candidates.itertuples():
        ramp = np.arange(entry.start-2,entry.start+2)
        for band in [1,2]:
            target=a[(a.seq==entry.seq)&(a.band==band)]
            ref=target.iloc[0]
            pool=objects[(objects.band==band)&(objects.rc==ref.rc)&
                         ((objects.mag-target.med.median()).abs()<=.75)]
            d=60*np.hypot(.985*(pool.ra-ref.ra),pool.dec-ref.dec)
            pool=pool.loc[d[d<=15].sort_values().index]
            near=table.loc[pool.index,ramp].dropna().head(250)
            delta=near.iloc[:,2:].mean(axis=1)-near.iloc[:,:2].mean(axis=1)
            change=entry.dm_r if band==2 else entry.dm_g
            report.append(dict(seq=entry.seq,band=band,n=len(near),delta=change,rc=ref.rc,
                               median_ref=delta.median(),mad_ref=(delta-delta.median()).abs().median(),
                               n_as_extreme=(delta.abs()>=abs(change)).sum(),p99_abs=delta.abs().quantile(.99),
                               corrected=change-delta.median()))
    return write_csv(report,"controls")


def other_field(seqs):
    # Second pointing on a different CCD. No merging and no assumption of simultaneity.
    q=records()
    q=q[(q.fieldid==1507)&(q.filterid<=2)&q.seq.isin(seqs)&(q.sep<.8)]
    edges=Time([f"{i}-07-01" for i in range(2018,2027)]).mjd
    out=[]
    for row in q.itertuples():
        k=((row.catflags==0)&(row.magerr<.1)&(row.magerr>0)&(row.mag>=13.4)&(row.mag<20.5))
        h=pd.DataFrame(dict(t=row.hmjd[k],mag=row.mag[k])).groupby(np.floor(row.hmjd[k])).median()
        for year,g in h.groupby(2017+np.searchsorted(edges,h.t,side="right")):
            out.append(dict(seq=row.seq,band=row.filterid,year=year,oid=row.objectid,
                            n=len(g),tmin=g.t.min(),tmax=g.t.max(),median=g.mag.median()))
    return write_csv(out,"alternate_field")


def month_test(h,candidates):
    # Brightness contrast on paired g and r nights and inside the repeated winter window.
    q=h[h.seq.isin(candidates.seq)]
    joined=q.pivot(index=["seq","year","night"],columns="filterid",values="mag").dropna().reset_index()
    records=[]
    for e in candidates.itertuples():
        for band in [1,2]:
            subset=q[(q.seq==e.seq)&(q.filterid==band)]
            paired=joined[joined.seq==e.seq].rename(columns={band:"mag"})
            month=pd.to_datetime(Time(subset.t.values,format="mjd").datetime).month
            winter=subset[np.isin(month,[11,12,1,2])]
            for name,data in [("paired",paired),("Nov-Feb",winter),("all",subset)]:
                for y in range(e.start-2,e.start+2):
                    vals=data.loc[data.year==y,"mag"]
                    records.append(dict(seq=e.seq,band=band,subset=name,year=y,n=len(vals),
                                        med=vals.median(),q25=vals.quantile(.25),q75=vals.quantile(.75)))
    return write_csv(records,"conditioned")


def main():
    h,a=sample()
    candidates=rank(a).head(5)
    ids=names(candidates.seq)
    print(ids[["seq","Mon","vsx","plx4","neighbor_as"]])
    print(controls(candidates,a).round(4).to_string(index=False))
    other_field(candidates.seq)
    d=month_test(h,candidates)
    summaries=[]
    for (seq,band,sub),group in d.groupby(["seq","band","subset"]):
        x=group.sort_values("year")
        summaries.append(dict(seq=seq,band=band,subset=sub,min_n=x.n.min(),
                              delta=x.med.iloc[2:].mean()-x.med.iloc[:2].mean()))
    print(pd.DataFrame(summaries).round(3).to_string(index=False))
    write_csv(a[a.seq.isin(candidates.seq)].sort_values(["seq","band","year"]),"seasons")


if __name__=="__main__":
    main()
