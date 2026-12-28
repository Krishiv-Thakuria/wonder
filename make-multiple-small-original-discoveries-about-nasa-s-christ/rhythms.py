"""Seasonal sine fits, other telescopes and dependence on sampling or harmonics."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from astropy.time import Time
from modulation import PERIOD, OTHER, SEQ, design, fit, wave, patrol, ztf, add_year
from blink import write_csv
from common import tess, DATA,OUT
from ground import visits

NTRIAL=30000


def harmonic(d,p):
    first=design(d,p)
    second=design(d,p/2)[:,:2]
    a=np.column_stack([first,second])
    b=np.linalg.lstsq(a,d.flux.to_numpy(),rcond=None)[0]
    return np.linalg.norm(b[:2]),np.linalg.norm(b[-2:])


def curve(d,p):
    grid=np.linspace(.97*p,1.03*p,241)
    best=max((fit(d,j)["power"],j) for j in grid)
    return dict(peak=best[1],peak_power=best[0],peak_amp=fit(d,best[1])["amp"])


def simultaneous(series,days):
    """Circular confidence sets for sine/cosine coefficient pairs.

    Delete each time block in turn, then use signed jackknife perturbations.
    A single max statistic spans both stars and all eligible seasons.
    """
    rng=np.random.default_rng(18822+days)
    # Same sign for calendar blocks shared between targets.
    blocks={key:np.floor(d.t.to_numpy()/days).astype(int) for key,d in series.items()}
    all_b=np.unique(np.concatenate(list(blocks.values())))
    weights=rng.choice([-1.,1.],size=(len(all_b),NTRIAL))
    worst=np.zeros(NTRIAL)
    scales={}
    for (n,year),d in series.items():
        group=blocks[n,year]
        b=np.unique(group)
        drop=[]
        for i in b:
            alt=fit(d[group!=i],PERIOD[n])
            drop.append([alt["cosine"],alt["sine"]])
        z=(np.array(drop)-np.mean(drop,axis=0))*np.sqrt((len(b)-1)/len(b))
        scale=np.linalg.norm(z)
        signs=weights[np.searchsorted(all_b,b)]
        length=np.linalg.norm(z.T@signs,axis=0)
        worst=np.maximum(worst,length/scale)
        scales[n,year]=scale
    critical=np.percentile(worst,95)
    return {k:v*critical for k,v in scales.items()}


def recent():
    both={}
    rows=[]
    for n,p in PERIOD.items():
        v=patrol(n)
        loose=patrol(n,.20)
        write_csv(v[["year","camera","ref","t","flux","err","exposures","first_image"]],f"visits{n}")
        for year,d in v.groupby("year"):
            if year<2018 or year>2025 or len(d)<30 or np.ptp(d.t)<100:
                continue
            model=fit(d,p)
            both[n,year]=d
            a1,a2=harmonic(d,p)
            omit=[]
            if d.ref.nunique()>1:
                omit=[fit(d[d.ref!=r],p)["amp"] for r in d.ref.unique()]
            f=loose[loose.year==year]
            night=d.groupby(["ref",np.floor(d.t+.5).rename("night")])[["t","flux"]].median().reset_index()
            rows.append(dict(Mon=n,year=year,n=len(d),refs=d.ref.nunique(),span=np.ptp(d.t),
                             period=p,**model,**curve(d,p),alt_period=OTHER[n],alt_amp=fit(d,OTHER[n])["amp"],
                             harmonic_fundamental=a1,harmonic_half=a2,loose_amp=fit(f,p)["amp"],
                             nightly_amp=fit(night,p)["amp"],
                             min_drop_ref=min(omit,default=np.nan),max_drop_ref=max(omit,default=np.nan)))
    for step in [3,7,14,28]:
        radii=simultaneous(both,step)
        for row in rows:
            row[f"radius_{step}"]=radii[row["Mon"],row["year"]]
    return both,write_csv(rows,"rhythms")


def transfer(both):
    out=[]
    for n,p in PERIOD.items():
        for band,data in ztf(n):
            for year,d in data.groupby("year"):
                if (n,year) not in both or len(d)<5:
                    continue
                model=fit(both[n,year],p)
                u=wave(d.t.values,p,model)
                x=d.flux.to_numpy()
                slope=np.polyfit(u,x,1)[0]
                base=x-x.mean()
                pred=u-u.mean()
                rho=spearmanr(u,x).statistic
                report={}
                if len(d)>=10 and np.ptp(d.t)>40:
                    report=fit(d,p)
                out.append(dict(Mon=n,year=year,band=band,n=len(d),flag=4096 if n==21 else 0,
                                span=np.ptp(d.t),rho=rho,slope=slope,**report,
                                same_scale_rms=np.mean((base-pred)**2)**.5,
                                constant_rms=np.mean(base**2)**.5))
    return write_csv(out,"ztf_transfer")


def satellite(both):
    out=[]
    for n,p in PERIOD.items():
        for sec in [6,33,87,111]:
            t,a,r,*_=tess(n,sec)
            x=a[:,r==r.min()][:,0]
            if np.median(x)<10:
                continue
            d=pd.DataFrame(dict(t=t,flux=x))
            d=d.groupby(np.floor(48*t)).median().reset_index(drop=True)
            d["ref"]="TESS"
            d=add_year(d)
            year=d.year.mode().iloc[0]
            res=fit(d,p)
            s=both.get((n,year))
            rho=np.nan if s is None else spearmanr(wave(d.t,p,fit(s,p)),d.flux).statistic
            out.append(dict(Mon=n,sector=sec,year=year,bins=len(d),period=p,
                            relative_amp=res["amp"]/d.flux.median(),power=res["power"],
                            phase=res["phase"],ground_rho=rho))
    return write_csv(out,"tess_transfer")


def comparisons(both):
    controls=pd.read_csv(OUT/"ground_refs.csv")
    rows=[]
    from ground import sky_patrol
    for ref in controls.itertuples():
        data=sky_patrol("s"+str(ref.objectid),(ref.ra,ref.dec))
        v=add_year(visits(data[data.t<4402]))
        for (n,year),d in both.items():
            u=v[(v.year==year)&v.ref.isin(d.ref)]
            if len(u)<12:
                continue
            result=fit(u,PERIOD[n])
            rows.append(dict(Mon=n,year=year,objectid=ref.objectid,n=len(u),**result))
    return write_csv(rows,"rhythm_refs")


def main():
    both,a=recent()
    print(a[["Mon","year","n","amp","power","peak_amp","radius_7","radius_14","radius_28",
             "min_drop_ref","max_drop_ref","alt_amp","loose_amp","nightly_amp"]].round(3).to_string(index=False))
    print(transfer(both)[["Mon","year","band","n","rho","amp","power","phase"]].round(3).to_string(index=False))
    print(satellite(both).round(3).to_string(index=False))
    b=comparisons(both)
    print(b.groupby(["Mon","year"]).amp.max().round(3))


if __name__=="__main__":
    main()
