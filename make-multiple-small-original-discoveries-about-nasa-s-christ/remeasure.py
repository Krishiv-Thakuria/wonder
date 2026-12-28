"""Measure calibrated ZTF science images at fixed member positions using two circular apertures.

A calibration ensemble supplies each image's aperture offset. The ensemble is
not used in selecting the targets or in the underlying detection-catalog search.
"""
import argparse
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates, gaussian_filter
from astropy.wcs import WCS
from astropy.io import fits
from exposures import fetch, IMAGE_DIR, url
from common import OUT, members
from seasons import field,sample,rank
from tile import xyz
from blink import write_csv


def calibrators(band):
    f=field()
    use=f[(f.rc==5)&(f.band==band)]
    ref=use.groupby("objectid").agg(ra=("ra","first"),dec=("dec","first"),
                                     mag=("med","median"),seasons=("med","size"),scatter=("med","std"))
    m=members()
    near,_=cKDTree(xyz(m.ra,m.dec)).query(xyz(ref.ra,ref.dec))
    # A location match within 8 arcsec of a candidate member is disallowed.
    clean=(near*206265>8)&ref.mag.between(15,17.25)&(ref.seasons==7)&(ref.scatter<.04)
    return ref[clean].sort_index()


def measure(im,w,stars,radius,north=False):
    """Instrumental counts from fixed celestial coordinates. Fractional edge weights."""
    x,y=w.world_to_pixel_values(stars.ra.to_numpy(),stars.dec.to_numpy())
    amps=[]
    yy,xx=np.mgrid[-11:12,-11:12]
    for u,v in zip(x,y):
        i,j=int(round(u)),int(round(v))
        # Reject off-silicon positions before slicing. Negative numpy indices
        # would otherwise wrap to the opposite edge of the image.
        if i<11 or j<11 or i>=im.shape[1]-11 or j>=im.shape[0]-11:
            amps.append([np.nan]*5)
            continue
        sub=im[j-11:j+12,i-11:i+12]
        if sub.shape!=xx.shape or not np.isfinite(sub).all():
            amps.append([np.nan]*5)
            continue
        dx,dy=xx+i-u,yy+j-v
        r=np.hypot(dx,dy)
        sky_mask=(r>6)&(r<10)
        # On this ZTF readout channel detector y decreases towards celestial north.
        if north:
            sky_mask &= dy < -1
        sky=sub[sky_mask]
        background=np.median(sky)
        rms=1.4826*np.median(abs(sky-background))
        wt=np.clip(radius+.5-r,0,1)
        if north:
            wt *= np.clip(.5-dy,0,1)
        signal=(sub-background)*wt
        flux=signal.sum()
        if flux<=0 or rms<=0:
            amps.append([np.nan]*5)
            continue
        snr=flux/np.sqrt(flux/6.2+rms**2*(np.sum(wt**2)+np.sum(wt)**2*1.57/len(sky)))
        amps.append([-2.5*np.log10(flux),snr,(signal*dx).sum()/flux,(signal*dy).sum()/flux,background])
    return pd.DataFrame(amps,columns=["raw","snr","dx","dy","bg"],index=stars.index)


def stamp(im,w,ra,dec,background,zp,seeing):
    """North up and east left, 1 arcsec/pixel. Smooth to a common approximate FWHM."""
    yy,xx=np.mgrid[-14:15,-14:15]
    x,y=w.world_to_pixel_values(ra-xx/(3600*np.cos(np.deg2rad(dec))),dec+yy/3600)
    data=map_coordinates(im,[y,x],order=1,mode="nearest")-background
    blur=np.sqrt(max(0,3.2**2-seeing**2))/2.355
    return gaussian_filter(data,blur)*10**(.4*(25-zp))


def image_photometry(manifest,h,candidates):
    cals={b:calibrators(b) for b in (1,2)}
    target=members().loc[candidates]
    report=[]
    cutouts={}
    for z in manifest.itertuples():
        path=IMAGE_DIR/url(z).split("/")[-1]
        if not path.is_file():
            raise FileNotFoundError(path)
        im,header=fits.getdata(path,header=True)
        assert header["FILTER"]=="ZTF_"+z.filtercode[-1] and header["CCDID"]==2
        w=WCS(header)
        ref=cals[z.fid]
        assert header["CD2_2"] < 0
        for radius,north in [(2.5,False),(3.5,False),(2.5,True),(3.5,True)]:
            ref_lc=measure(im,w,ref,radius,north)
            zeropoints=(ref.mag-ref_lc.raw)[ref_lc.snr>30].dropna()
            assert len(zeropoints)>15
            zp=zeropoints.median()
            mad=(zeropoints-zp).abs().median()
            m=measure(im,w,target,radius,north)
            for seq,s in m.iterrows():
                src=target.loc[seq]
                t=z.obsjd-2400000.5
                same=h[(h.seq==seq)&(h.filterid==z.fid)&(h.night==int(t))]
                # The catalog gives a nightly median, possibly including other frames.
                report.append(dict(seq=seq,band=z.fid,year=z.season,night=z.night,radius=radius,north=north,
                                   n_ref=len(zeropoints),zp=zp,zp_mad=mad,seeing=header["SEEING"],
                                   mag=s.raw+zp,approx_snr=s.snr,dx=s.dx,dy=s.dy,
                                   catalog_night=same.mag.median()))
                if radius==2.5 and z.fid==2 and not north:
                    cutouts[(seq,z.night)]=stamp(im,w,src.ra,src.dec,s.bg,zp,header["SEEING"])
    return pd.DataFrame(report),cutouts


def main(partial=False):
    if not partial:
        fetch()
    manifest=pd.read_csv(OUT/"exposures.csv")
    if partial:
        manifest=manifest[[ (IMAGE_DIR/url(z).split("/")[-1]).exists() for z in manifest.itertuples() ]]
    h,a=sample()
    best=rank(a).head(5)
    df,cutouts=image_photometry(manifest,h,best.seq.values)
    df["difference"]=df.mag-df.catalog_night
    print(df.groupby(["seq","band","radius","north"]).agg(n=("mag","size"),snr=("approx_snr","min"),
          dmag=("difference","median"),abs_dmag=("difference",lambda s:s.abs().median()),
          xpos=("dx","median"),ypos=("dy","median")).round(3))
    if partial:
        return
    write_csv(df,"apertures")
    summaries=[]
    for z in best.itertuples():
        s=df[df.seq==z.seq]
        for (band,radius,north),g in s.groupby(["band","radius","north"]):
            left=g[g.year.between(z.start-2,z.start-1)]
            right=g[g.year.between(z.start,z.start+1)]
            summaries.append(dict(seq=z.seq,band=band,radius=radius,north=north,n0=left.mag.count(),n1=right.mag.count(),
                                  agreeing=int(np.sum(np.sign(z.dm_r)*(right.mag.to_numpy()[:,None]-left.mag.to_numpy())>0)),
                                  pairs=left.mag.count()*right.mag.count(),
                                  delta=right.mag.median()-left.mag.median(),
                                  paired_catalog=right.catalog_night.median()-left.catalog_night.median(),
                                  dx=g.dx.abs().median(),dy=g.dy.abs().median(),
                                  n_mag=g.mag.notna().sum(),n_matches=g.catalog_night.notna().sum()))
    print(write_csv(summaries,"image_check").round(3))
    montage(best,df,cutouts)


def montage(best,df,cutouts):
    from figures import plt,GRAY,INK,TEAL,ROSE
    fig=plt.figure(figsize=(11.5,11.2))
    fig.text(.07,.944,"NGC 2264      /      DIRECT IMAGE CHECK      •      ZTF  r  BAND",color=TEAL,fontweight="bold")
    fig.text(.068,.895,"How the stars looked to the telescope",fontweight="bold",size=23)
    fig.text(.07,.859,"Each side combines four nights selected by image quality. The third column shows the change in light.",size=11)
    for x,label in zip([.308,.491,.674],["Earlier","Later","Later − earlier"]):
        fig.text(x,.811,label,ha="center",fontweight="bold")
    offsets=[]
    for i,z in enumerate(best.itertuples()):
        y=.718-i*.14
        q=df[(df.seq==z.seq)&(df.band==2)&(df.radius==2.5)&(~df.north)]
        stamp_list=[]
        for lo in [z.start-2,z.start]:
            sel=q[q.year.between(lo,lo+1)]
            stamp_list.append(np.nanmedian([cutouts[z.seq,s] for s in sel.night],axis=0))
        l,r=stamp_list
        # Find signed residual relative to the catalog position, excluding unrelated peaks.
        yy,xx=np.mgrid[-14:15,-14:15]
        residual=-np.sign(z.dm_r)*(r-l)
        weight=np.where(np.hypot(xx,yy)<=3.5,np.maximum(residual,0),0)
        dx,dy=np.average(xx,weights=weight),np.average(yy,weights=weight)
        offsets.append(dict(seq=z.seq,west_as=dx,north_as=dy,dist_as=np.hypot(dx,dy)))
        fig.text(.065,y+.015,"Mon-"+members().loc[z.seq].Mon,fontweight="bold",size=14)
        fig.text(.065,y-.016,f"{z.start-2}–{str(z.start)[2:]}  /  {z.start}–{str(z.start+2)[2:]}",size=10,color=GRAY)
        vmax=max(np.nanmax(l[11:18,11:18]),np.nanmax(r[11:18,11:18]))
        for x,dat in zip([.308,.491],[l,r]):
            ax=fig.add_axes([x-.061,y-.06,.122,.12])
            ax.imshow(np.arcsinh(dat/vmax*10),origin="lower",cmap="magma",vmin=-.15,vmax=3.1)
            ax.scatter(14,14,s=690,facecolors="none",edgecolors="#8af2e6",lw=1)
            ax.axis("off")
        ax=fig.add_axes([.613,y-.06,.122,.12])
        ax.imshow(r-l,origin="lower",cmap="RdBu_r",vmin=-vmax*.75,vmax=vmax*.75)
        ax.axis("off")
        change=q[q.year.between(z.start,z.start+1)].mag.median()-q[q.year.between(z.start-2,z.start-1)].mag.median()
        fig.text(.78,y+.014,f"{10**(-.4*change):.2f}× light",color=TEAL if change<0 else ROSE,
                 fontweight="bold",size=14)
        fig.text(.78,y-.015,"4 + 4 nights",color=GRAY)
    fig.text(.068,.062,"Red indicates a gain, blue a loss. Each row shares a brightness scale across the first two panels. The field is 29″ wide.",size=10)
    fig.text(.068,.037,"North up, east left. Ratios use aperture medians on these nights only.    •    Zwicky Transient Facility via NASA/IPAC IRSA",size=9,color=GRAY)
    write_csv(offsets,"image_offsets")
    fig.savefig(OUT/"exposures.png",dpi=155)
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--partial",action="store_true")
    main(parser.parse_args().partial)
