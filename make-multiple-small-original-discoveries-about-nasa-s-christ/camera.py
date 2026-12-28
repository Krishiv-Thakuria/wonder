"""Independent follow-up with camera-matched ASAS-SN g light curves.

Includes negative flux measurements and separates visits sharing a reference.
Snapshot capped to the data available in the December 2026 search.
"""
from astropy.time import Time
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr

from common import DATA, OUT, members
from ground import sky_patrol, visits
from seasons import field, sample
from tile import xyz
from localgaia import survey
from blink import write_csv

STOP=2461402.0
TARGETS=[5106,4877,5249]


def references():
    m=members()
    a=survey()
    g=field()
    g=g[(g.rc==5)&(g.band==1)]
    s=g.groupby("objectid").agg(ra=("ra","first"),dec=("dec","first"),mag=("med","median"),
                                 n=("year","size"),scatter=("med","std"))
    s=s[(s.n==7)&s.mag.between(15.4,16.8)&(s.scatter<.025)].copy()
    tree=cKDTree(xyz(a.ra,a.dec))
    dist,idx=tree.query(xyz(s.ra,s.dec),k=2)
    dist*=206265
    s["sep"]=dist[:,1]
    s["dm"]=cKDTree(xyz(m.ra,m.dec)).query(xyz(s.ra,s.dec))[0]*206265
    s["target_dist_arcmin"]=60*np.hypot((s.ra-m.loc[5106].ra)*.985,s.dec-m.loc[5106].dec)
    return s[(s.sep>25)&(dist[:,0]<.6)&(s.dm>30)&(s.target_dist_arcmin<10)].sort_values("target_dist_arcmin")


def fetch_all():
    m=members()
    refs=references()
    groups={}
    for k,s in pd.concat([m.loc[TARGETS,["ra","dec"]],refs[["ra","dec"]]]).iterrows():
        name="s"+str(k)
        try:
            sky_patrol(name,(s.ra,s.dec))
        except (IndexError,AssertionError):
            print("No match within 1 arcsec",k,flush=True)
            continue
        f=DATA/f"live{name}sub.csv"
        d=pd.read_csv(f,comment="#")
        d=d[(d.band=="g")&(d.bjd<STOP)].copy()
        assert d.image.is_unique
        d["t"]=d.bjd-2457000
        groups[k]=d.sort_values("t")
        print(k,len(d),d.source_id.iloc[0],flush=True)
    return refs,groups


def group_visits(groups,limit=.14):
    rows=[]
    for seq,q in groups.items():
        d=q[(q.native_quality==0)&(q.good_image==1)&
            (q.flux_err_mjy>0)&(q.flux_err_mjy<limit)]
        if len(d)<2 or not (d.groupby(["camera","reference_id"]).t.diff()<=.03).any():
            print("No visits",seq,limit)
            continue
        v=visits(d)
        v["seq"]=seq
        v["date"]=Time(v.t.values+2457000,format="jd").isot
        rows.append(v)
    return pd.concat(rows,ignore_index=True)


def months(v,limit):
    # Each difference compares the same camera and reference image.
    rows=[]
    for (k,cam,ref),q in v.groupby(["seq","camera","ref"]):
        for a,b in [("2025-12","2026-01"),("2026-09","2026-10"),
                    ("2020","2026"),("2023","2026")]:
            x=q[q.date.str.startswith(a)]
            y=q[q.date.str.startswith(b)]
            # For the year pairs use only the shared September to December months.
            if len(a)==4:
                x=x[x.date.str[5:7]>="09"]
                y=y[y.date.str[5:7]>="09"]
            if len(x) and len(y):
                rows.append(dict(seq=k,limit=limit,camera=cam,ref=ref,early=a,late=b,
                                 n1=len(x),n2=len(y),med1=x.flux.median(),med2=y.flux.median(),
                                 delta=y.flux.median()-x.flux.median()))
    return rows


def ztf_late():
    z=pd.read_csv(OUT/"forecast.csv")
    d=pd.read_csv(OUT/"late_images.csv")
    return d[(d.band==1)&(d.radius==2.5)&~d.north].merge(
        z[z.fid==1][["night","obsjd"]],on="night",validate="many_to_one")


def pairs(v,h,late):
    rows=[]
    for k in TARGETS:
        c=h[(h.seq==k)&(h.filterid==1)][["t","mag"]].copy()
        c["t"]-=56999.5
        c["sample"]="archive"
        d=late[late.seq==k][["obsjd","mag"]].copy()
        d["t"]=d.obsjd-2457000
        d["sample"]="extension"
        z=pd.concat([c,d],ignore_index=True)
        u=v[v.seq==k]
        if u.empty:
            continue
        for s in z.itertuples():
            # Closest visit only, a different tolerance for sparse recent images.
            q=u.loc[(u.t-s.t).abs().idxmin()]
            if abs(q.t-s.t)>.5 and s.sample=="archive":
                continue
            rows.append(dict(seq=k,sample=s.sample,ztf_t=s.t,ztf_mag=s.mag,
                             date=q.date,lag_days=q.t-s.t,camera=q.camera,ref=q.ref,
                             flux=q.flux,error=q.err))
    return write_csv(rows,"ground_pairs")


def historical(h):
    # Context for selected recent swings. Pair differences share nights.
    rows=[]
    for k in TARGETS:
        g=h[(h.seq==k)&(h.filterid==1)].sort_values("t")
        t,m=g.t.values,g.mag.values
        sep=t[None,:]-t[:,None]
        diff=(m[None,:]-m[:,None])[(sep>=20)&(sep<=35)]
        rows.append(dict(seq=k,pairs=len(diff),brighten_2mag=(diff<=-2).sum(),
                         fade_2mag=(diff>=2).sum(),brightest_change=diff.min(),
                         faintest_change=diff.max()))
    return write_csv(rows,"ground_history")


def main():
    h,_=sample()
    refs,groups=fetch_all()
    write_csv(refs.reset_index(),"ground_refs")
    late=ztf_late()
    v=group_visits(groups)
    write_csv(v[(v.seq.isin(TARGETS))&(v.date>="2025-10")],"ground_recent")
    stats=[]
    for limit in [.14,.2,np.inf]:
        q=v if limit==.14 else group_visits(groups,limit)
        stats.extend(months(q,limit))
    s=write_csv(stats,"ground_cameras")
    for (limit,early),g in s.groupby(["limit","early"]):
        print(limit,early)
        print(g.groupby("seq").delta.agg(["size","min","median","max"]).round(3))
    p=pairs(v,h,late)
    print(p[p["sample"]=="extension"].drop(columns=["ref"]).round(3).to_string(index=False))
    for (k,cam),g in p[p["sample"]=="archive"].groupby(["seq","camera"]):
        print(k,cam,len(g),round(spearmanr(-g.ztf_mag,g.flux).statistic,3))
    print(historical(h))
    print(v[v.seq.isin(TARGETS)&(v.date>="2025-11")].groupby(["seq",v.date.str[:7]]).flux.agg(["size","median"]).round(3))


if __name__=="__main__":
    main()
