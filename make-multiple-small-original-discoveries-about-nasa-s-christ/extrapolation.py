"""Exhibit V366's fixed prediction and check where it is too simple."""
import matplotlib.pyplot as plt
from astropy.time import Time
import numpy as np
import pandas as pd
from colors import rho
from forecast import SEQ, fit, training
from seasons import sample, EDGES
from blink import write_csv
from common import OUT


def further(h,obs):
    # These baselines were NOT part of the frozen pass rule.
    rows=[]
    for b in [1,2]:
        d=training(h,b)
        q=obs[(obs.radius==2.5)&(obs.band==b)].sort_values("obsjd")
        t=q.obsjd.to_numpy()-2400000.5
        obs_mag=q.mag.to_numpy()
        model,period,_=fit(d)
        pred=model.model(t,1/period)
        np.testing.assert_allclose(q.pred,pred,rtol=0,atol=1e-6)
        # Compare the forecast to assuming a bright season and to prior recurrence.
        bright=d.mag.quantile(.25)
        match=h[(h.seq==SEQ)&(h.filterid==b)]
        for name,vals in [("forecast",pred),("bright_quartile",np.full(len(q),bright))]+[
                (f"repeat_{i}yr",np.array([match[abs(match.t-(day-365.25*i))<=35].mag.median()
                                          for day in t])) for i in [2,3,4]]:
            ok=np.isfinite(vals)
            a,c=vals[ok],obs_mag[ok]
            if not ok.any():
                continue
            rows.append(dict(band=b,model=name,n=len(a),mae=abs(a-c).mean(),
                             forecast_same_dates_mae=abs(pred[ok]-c).mean(),rank_r=rho(a,c),
                             mean_prediction_error=(a-c).mean()))
    print(write_csv(rows,"other_baselines").round(3).to_string(index=False))


def years(t):
    return Time(t,format="mjd").decimalyear


def figure(h,obs):
    fig=plt.figure(figsize=(12.4,9.6),facecolor="#fdfcf8")
    ink="#193143"
    gray="#496073"
    rust="#b5411b"
    teal="#00756c"
    pale="#f7ebd0"
    def label(x,y,s,sz=11,col=ink,strong=False):
        fig.text(x,y,s,fontsize=sz,color=col,fontweight="bold" if strong else "normal")
    def axis(bounds):
        ax=fig.add_axes(bounds,facecolor="#fdfcf8")
        ax.spines[:].set_visible(False)
        ax.tick_params(color="#fdfcf8",labelcolor=gray,labelsize=9,pad=3)
        ax.grid(axis="y",color="#e3e6e4",zorder=0)
        return ax
    label(.063,.948,"V366 MON    /    MON-423    /    ZWICKY TRANSIENT FACILITY",10,teal,True)
    label(.061,.893,"The star returned to a bright state",25,ink,True)
    label(.063,.854,"The curve was fixed before measuring 16 later images. It captures the return to brightness but misses the rapid swings.",11.7)
    for i,(band,c,title) in enumerate([(2,rust,"Red filter"),(1,teal,"Green filter")]):
        y=.568-.28*i
        ax=axis([.086,y,.536,.192])
        z=axis([.688,y,.272,.192])
        pts=training(h,band)
        model,period,_=fit(pts)
        q=h[(h.seq==SEQ)&(h.filterid==band)]
        a=obs[(obs.radius==2.5)&(obs.band==band)]
        t=a.obsjd.to_numpy()-2400000.5
        for px,ts in [(ax,np.arange(EDGES[0],61400,2)),(z,np.arange(t.min()-30,t.max()+30,1))]:
            px.plot(years(ts),model.model(ts,1/period),lw=1.9,c=ink,zorder=3)
            px.scatter(years(t),a.mag,s=46,c=c,edgecolors="white",lw=.8,zorder=5)
        ax.axvspan(2025.83,2026.91,color=pale,zorder=0)
        ax.scatter(years(q.t.values),q.mag,s=7,c="#a5b3bd",lw=0,alpha=.7,zorder=1)
        ax.scatter(years(pts.t.values),pts.mag,s=16,c=c,lw=0,zorder=4)
        ax.set_xlim(2018.45,2026.95)
        ax.set_xticks(range(2019,2027))
        ax.set_ylim((19.3,15.78) if band==2 else (20.64,16.86))
        ax.set_ylabel("Magnitude",size=10,color=gray)
        ax.set_title(f"{title}    /    {period:.0f}-day fit",loc="left",fontsize=12,weight="bold",color=c,pad=10)
        z.set_facecolor(pale)
        z.axhline(a.constant.iloc[0],lw=1.6,c=gray,ls="--")
        z.set_ylim((17.4,15.83) if band==2 else (18.7,17.05))
        z.set_xticks([2025.84,2026.08,2026.33,2026.58,2026.82],["Nov ’25","Feb","May","Aug","Oct ’26"])
        z.set_xlim(2025.77,2026.88)
        z.set_title(f"{len(a)} withheld images   /   error {a.abs_pred.mean():.2f} mag",loc="left",fontsize=11.5,
                    weight="bold",color=c,pad=10)
    label(.063,.208,"Higher is brighter. Small gray dots show individual nights. Colored dots show 25-day medians before July 2025,",10,gray)
    label(.063,.185,"then direct image measurements in the shaded interval. At right the dashed line is the median of the earlier bins.",10,gray)
    label(.063,.136,"How far back does it work?",13,ink,True)
    label(.063,.100,"The red curve tracks the broad Gaia changes in 2014–18. It overstates the swings in even earlier Pan-STARRS data.",11,ink)
    label(.063,.071,"Only about two full repetitions were available for fitting. A precise period, an orbit and future recurrences remain unproven.",10.5,ink)
    label(.063,.026,"ZTF DR24 and IRSA images  •  Test fixed in commit c36dd2a  •  Error is mean absolute error in magnitudes",9,gray)
    fig.savefig(OUT/"wave.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    h,_=sample()
    d=pd.read_csv(OUT/"withheld.csv")
    further(h,d)
    figure(h,d)
