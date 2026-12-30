"""Re-extract TIC 392508661 after a blind dip overlaps a sky-pixel crossing."""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from field import pixels,target
from download import lightcurve
from scan import analyze
from movers import predict,centroid
from controls import plt,RESULT,INK,TEAL,ORANGE

TIC=392508661
SEC=91


def contrast(v,start,k):
    # Exactly the 32-sample event and the two 32-sample sidebands used
    # in scan.py. Positive = lost light.
    return (.5*np.mean(v[start-48:start-16])+.5*np.mean(v[start+k+16:start+k+48])
            -np.mean(v[start:start+k]))


def main():
    row=target(TIC,SEC)
    lc=lightcurve(row['product'])
    event=analyze(lc)['events'][0]
    i,k,t0=event['start'],event['k'],event['btjd']
    assert event['sign']==1 and k==32
    with fits.open(lc) as h,fits.open(pixels(row)) as hd:
        lcdata=h[1].data
        d=hd[1].data
        w=WCS(hd[2].header,naxis=2)
        mask=hd[2].data.astype(int)
        ap=(mask&2)>0
        sky=(mask&4)>0
        stamp=d['FLUX'].astype(float)
        raw=stamp+d['FLUX_BKG'].astype(float)
        t=d['TIME'].astype(float)
        dt=(t-t0)*24
        ok=(d['QUALITY']==0)&np.isfinite(raw).all(axis=(1,2))&np.isfinite(t)
        assert (lcdata['CADENCENO']==d['CADENCENO']).all()
        sap=lcdata['SAP_FLUX'].astype(float)
        assert np.nanmax(abs(sap[ok]-stamp[ok][:,ap].sum(axis=1)))<.01
        # Compare a local time-invariant star template with the reconstructed
        # pre-sky image. A median over all non-aperture pixels tolerates a
        # point source in a minority of them. No orbit information used.
        ref=ok&(abs(dt)>=5)&(abs(dt)<8)
        template=np.median(raw[ref],axis=0)
        res=raw-template
        # Work with differences so constant sky/stellar blends cancel.
        total=res[:,ap].sum(axis=1)
        def rebuild(bg):
            return total-ap.sum()*np.median(res[:,bg],axis=1)+np.median(sap[ref])
        med=rebuild(~ap)
        pipeline_mask=rebuild(sky)
        # A second, intentionally different choice on the other side of
        # the image. This one is an after-inspection sensitivity check.
        alt=rebuild((np.indices(ap.shape)[1]>=7)&~ap)
        sapbg=lcdata['SAP_BKG'].astype(float)
        base=sap[i-48:i-16].mean()*.5+sap[i+k+16:i+k+48].mean()*.5
        print('event',t0,event['score'],'SAP depth against local comparison (%)',100*event['delta']/base)
        out=[]
        for label,v in [('SAP',sap),('estimated_sky',sapbg),('pre_sky',total),
                        ('median_off_aperture',med),('median_flagged_sky',pipeline_mask),('median_right',alt)]:
            depth=contrast(v,i,k)
            # Nonoverlapping 128-cadence windows with all flags clear.
            pos=[j for j in range(48,len(t)-80,128) if ok[j-48:j+80].all() and abs(t[j]-t0)>.5]
            controls=np.array([contrast(v,j,k) for j in pos])
            out.append(dict(method=label,btjd=t0,depth_e_s=depth,controls=len(controls),
                   control_std=controls.std(ddof=1),control_q025=np.quantile(controls,.025),
                   control_q975=np.quantile(controls,.975)))
        table=pd.DataFrame(out)
        print(table.round(4).to_string(index=False))
        table.to_csv(RESULT/'agnia.csv',index=False,float_format='%.12g')
        times=[];obs=[];diffs=[];jd=[]
        for hour in np.arange(0,3.51,.5):
            g=ok&(abs(dt-hour)<.2)
            image=np.median(res[g],axis=0)
            diffs.append(image)
            times.append(np.mean(dt[g]))
            obs.append(centroid(image))
            jd.append(Time(np.median(t[g]-d['TIMECORR'][g])+2457000,format='jd',scale='tdb').utc.jd)
        pred=predict(847,jd)
        xp,yp=w.world_to_pixel_values(pred[:,0],pred[:,1])
        xo,yo=np.array(obs).T
        ra,dec=w.pixel_to_world_values(xo,yo)
        dist=np.hypot((ra-pred[:,0])*np.cos(np.deg2rad(dec)),dec-pred[:,1])*3600
        track=pd.DataFrame(dict(jd_utc=jd,dt_hr=times,x=xo,y=yo,x_jpl=xp,y_jpl=yp,
                                ra=ra,dec=dec,residual_arcsec=dist))
        print(track[['dt_hr','x','y','residual_arcsec']].round(3).to_string(index=False))
        track.to_csv(RESULT/'agnia_track.csv',index=False,float_format='%.13g')
        print('Median angular separation',np.median(dist))
    fig=plt.figure(figsize=(12.2,6.4),dpi=145)
    gs=fig.add_gridspec(2,2,width_ratios=[1,1.63],hspace=.18,wspace=.22,left=.058,right=.96,top=.75,bottom=.185)
    fig.text(.047,.902,'An asteroid made a star appear to fade',fontsize=22,color=INK,weight='bold')
    fig.text(.047,.831,'The telescope used pixels crossed by (847) Agnia to estimate the sky. A new background estimate removes the dip.',fontsize=11.6,color=INK)
    ax=fig.add_subplot(gs[:,0])
    ax.imshow(np.arcsinh(np.maximum(diffs[0],0)/4),origin='lower',cmap='magma')
    ax.contour(ap.astype(float),levels=[.5],colors=['#5cf2e7'],linewidths=2)
    ax.contour(sky.astype(float),levels=[.5],colors=['#f9ce85'],linewidths=1.25)
    ax.plot(xp,yp,color='white',ls='--',lw=1.15)
    ax.plot(xp[0],yp[0],'o',ms=16,mec='white',mfc='none',mew=1.5)
    ax.text(4.7,9.78,'Sky pixels',color='#f9ce85',fontsize=9.8,weight='bold')
    ax.text(6.9,5.35,'Star',color='#5cf2e7',fontsize=10,weight='bold')
    ax.text(2.7,1.0,'Agnia’s path',color='white',fontsize=9.8,weight='bold')
    ax.set_xticks([]);ax.set_yticks([])
    ax.set_title('TESS difference image',loc='left',color=INK,weight='bold',pad=9,fontsize=12)
    ax1=fig.add_subplot(gs[0,1]);ax2=fig.add_subplot(gs[1,1],sharex=ax1)
    cuts=np.arange(-4,4.01,1/6)
    for ax,v,color,txt in [(ax1,sap,ORANGE,'Published aperture flux'),(ax2,med,TEAL,'Re-extracted flux')]:
        av=np.array([np.mean(v[ok&(abs(dt-u)<1/12)]) for u in cuts])
        ax.axvspan(-k/60,k/60,color=ORANGE,alpha=.10)
        ax.axhline(np.median(v[ref]),lw=.9,ls='--',color='#8293a3')
        ax.plot(cuts,av,'o-',color=color,ms=3.6,lw=1.65)
        ax.set_ylim(34,59)
        ax.set_xlim(-4.1,4.1)
        ax.spines[['left','top','right']].set_visible(False)
        ax.text(.01,.86,txt,transform=ax.transAxes,color=INK,fontsize=10.5,weight='bold')
        ax.tick_params(colors=INK)
        ax.set_ylabel('Electrons / s',color=INK)
    ax1.set_title('Same four star pixels, different sky estimates',color=INK,loc='left',fontsize=12,pad=9,weight='bold')
    ax1.tick_params(labelbottom=False)
    ax2.set_xlabel('Hours from the flagged dip',color=INK)
    fig.text(.047,.052,'TIC 392508661  •  Sector 91  •  April 11, 2025. White markers show JPL predictions from TESS. Light curves use 10-minute bins.',fontsize=10,color=INK)
    fig.savefig(RESULT/'agnia.png')
    plt.close(fig)


if __name__=='__main__':main()
