"""Check Mon-1074 (Gaia19ave) on the same image scale as Mon-935."""
from astropy.time import Time
import numpy as np
import pandas as pd

from common import OUT, get
from irframes import IMAGES, path
from irdata import infrared
from colors import quality, visits, rho
from w2phot import measurements
from blink import write_csv

SEQ=3807
ALERT="https://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia19ave/"


def gaia_alert():
    file=get("lc3807.csv",ALERT+"lightcurve.csv/",b"Gaia19ave",pause=6)
    g=pd.read_csv(file,skiprows=1)
    g["mag"]=pd.to_numeric(g.averagemag,errors="coerce")
    q=g.dropna(subset=["mag"]).sort_values("JD(TCB)")
    return pd.DataFrame(dict(mjd=q["JD(TCB)"]-2400000.5,mag=q.mag))


def plan():
    d=infrared(SEQ)
    # Do not filter on measured magnitudes, signal-to-noise or fit quality here.
    q=d[(d.mjd>58300)&(d.mjd<60490)&(d.dist<1)&(d.qual_frame>0)&(d.moon_masked=="00")&
        (d.qi_fact>=.5)&(d.saa_sep>5)]
    rows=[]
    for i,(_,x) in enumerate(q.groupby((q.mjd.diff()>25).cumsum())):
        assert len(x)>=4
        idx=np.floor((np.arange(4)+.5)*len(x)/4).astype(int)
        rows.append(x.iloc[idx][["mjd","scan_id","frame_num"]].assign(visit=i))
    df=pd.concat(rows,ignore_index=True)
    assert len(df)==48
    df.to_csv(OUT/"alert_manifest.csv",index=False,float_format="%.8f")
    return df


def fetch():
    IMAGES.mkdir(exist_ok=True)
    z=plan()
    for row in z.itertuples():
        target,url=path(row)
        get("neoimg/"+target.name,url,b"SIMPLE",pause=6)
    return z



def main():
    df,refs,imgs=measurements(fetch(),stars=[SEQ])
    write_csv(df,"alert_frames")
    profile=visits(SEQ,quality(infrared(SEQ)))
    write_csv(profile,"alert_history")
    visits12=profile[profile.mjd>58300].reset_index(drop=True)
    q=pd.read_csv(OUT/"matched_strict.csv")
    x=q[q.seq==SEQ].reset_index(drop=True)
    assert len(x)==len(visits12)==12
    np.testing.assert_allclose(x.w2,visits12.w2,rtol=0,atol=1e-6)
    for cfg,g in df.groupby("config"):
        med=g.groupby("visit").diff_mag.median()
        t=x.loc[med.index]
        print("Config",cfg,"frames",len(g),"visits",len(med),"rank optical",rho(med,t.r),
              "profile agreement",rho(med,t.w2))
    ir=df[df.config==0].groupby("visit").diff_mag.agg(["median","std","size"])
    z=x.join(ir).join(visits12[["w1","w1_mad"]])
    alert=gaia_alert()
    z["gaia"]=[alert.mag[abs(alert.mjd-t)<28].median() for t in z.mjd]
    z["n_gaia"]=[(abs(alert.mjd-t)<28).sum() for t in z.mjd]
    print(write_csv(z,"alert_match").round(3).to_string(index=False))
    ref=refs.groupby(["visit","star"]).mag.median().unstack()
    write_csv(ref.reset_index(),"alert_controls")
    # Compare March 2019 with later March scans, holding orientation approximately fixed.
    rows=[]
    for j in [3,5,7,9,11]:
        for cfg,g in df.groupby("config"):
            a=g[g.visit==1]
            b=g[g.visit==j]
            if a.empty or b.empty:
                continue
            diff=b.diff_mag.median()-a.diff_mag.median()
            item=dict(config=cfg,visit=j,n1=len(a),n2=len(b),dm=diff,ratio=10**(-.4*diff),
                      header_diff=b.header_mag.median()-a.header_mag.median(),
                      min_gap=b.diff_mag.min()-a.diff_mag.max())
            if not cfg:
                changes=(ref.loc[j]-ref.loc[1]).dropna().abs()
                item.update(nref=len(changes),exceed=(changes>=abs(diff)).sum(),
                            med_ref=changes.median(),max_ref=changes.max())
            rows.append(item)
    table=write_csv(rows,"alert_contrasts")
    print(table[table.visit==11].round(3))
    display(z,imgs)


def display(z,imgs):
    import matplotlib.pyplot as plt
    from irfigure import stacked
    a,b=[stacked(imgs,SEQ,v) for v in (1,11)]
    scale=np.nanmax(a[28:37,28:37])
    left,right="#097376","#b54824"
    ink,gray="#172e45","#4b6172"
    fig=plt.figure(figsize=(11.5,7.5),facecolor="#fdfcf8")
    def lab(x,y,s,size=11,color=ink,bold=False):
        fig.text(x,y,s,fontsize=size,color=color,fontweight="bold" if bold else "normal")
    lab(.066,.945,"MON-1074    /    GAIA19AVE    /    NGC 2264 FIELD",10,left,True)
    lab(.064,.882,"Infrared light during a known fade",24,ink,True)
    lab(.066,.829,"Gaia reported the visible fade in February 2019. The following March had the brightest infrared visit in this series.")
    ax=fig.add_axes([.098,.453,.827,.281],facecolor="#fdfcf8")
    t=Time(z.mjd.to_numpy(),format="mjd").decimalyear
    for col,c,title in [("r",left,"Visible red"),("w2",right,"Infrared at 4.6 μm")]:
        f=100*10**(-.4*(z[col]-z[col].iloc[0]))
        ax.plot(t,f,lw=2,c=c,marker="o",ms=6,label=title)
    f=100*10**(-.4*(z["median"]-z["median"].iloc[0]))
    ax.scatter(t,f,s=54,marker="x",color="#5e2d16",label="Direct infrared apertures",zorder=5)
    ax.axvline(t[1],c=ink,lw=.8,ls=":",zorder=0)
    ax.set_ylim(0,175)
    ax.set_yticks([25,50,75,100,125,150],[f"{s}%" for s in [25,50,75,100,125,150]])
    ax.tick_params(length=0,pad=7,labelcolor=gray)
    ax.grid(axis="y",color="#e2e5e5")
    ax.spines[:].set_visible(False)
    ax.legend(ncols=3,loc="lower left",bbox_to_anchor=(-.02,1),frameon=False)
    lab(.066,.37,"Each series starts at 100% in October 2018. Visible dots are medians within 28 days of the infrared visits.",10,gray)
    for x,im,label in [(.067,a,"March 2019"),(.276,b,"March 2024"),(.485,a-b,"2019 − 2024")]:
        ax=fig.add_axes([x,.065,.182,.238])
        if x>.48:
            ax.imshow(im,origin="lower",cmap="RdBu_r",vmin=-scale*.55,vmax=scale*.55)
        else:
            ax.imshow(np.arcsinh(6*im/scale),origin="lower",cmap="magma",vmin=-.3,vmax=2.5)
        ax.set(xlim=(12,52),ylim=(12,52))
        ax.add_patch(plt.Circle((32,32),6.4,fill=False,lw=1.1,color=ink if x>.48 else "cyan"))
        ax.set_title(label,weight="bold",color=ink,size=11,pad=7)
        ax.axis("off")
    lab(.69,.272,"The circled source",13,ink,True)
    lab(.69,.224,"Both images share a scale.",10,gray)
    lab(.69,.187,"Red shows extra light in 2019.",10,gray)
    lab(.69,.15,"North up, east left. Width 55″.",10,gray)
    lab(.69,.092,"NASA / JPL-Caltech / NEOWISE",9,gray)
    lab(.69,.062,"ZTF DR24 via IRSA  •  ESA Gaia",9,gray)
    fig.savefig(OUT/"alert.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    main()
