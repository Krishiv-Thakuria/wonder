"""Check two strong signals against adjacent eclipsing binaries and TESS pixels."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import minimize_scalar
from scipy.stats import pearsonr,binned_statistic
from field import neighbors,target,pixels,coords
from scan import read
from download import lightcurve
from products import filenames
from controls import plt,INK,TEAL,ORANGE,RESULT

HIP=404156391
CEN=242328781
PAIRS={HIP:(404156386,'HIP 96515 A',[94,104,105]),CEN:(242328834,'V759 Cen',[101,102])}


def curve(name):
    meta,t,cad,ok,flux,err=read(lightcurve(name))
    return pd.DataFrame(dict(time=t[ok],sap=flux[0,ok],cad=cad[ok])).set_index('cad'),meta


def paired(tic,sec):
    row=target(tic,sec)
    one,meta=curve(row['product'])
    ref=filenames(sec).get(PAIRS[tic][0])
    if ref:
        two,_=curve(ref)
        # Adjacent apertures may share pixels. Never treat as independent data.
        one=one.join(two.sap.rename("neighbor"),how="inner")
    return one,meta


def hip_times(data):
    events=[]
    for sec,d in data.items():
        t=d.time.to_numpy()
        y=d.sap.to_numpy()/np.median(d.sap)
        idx=np.flatnonzero(y<.77)
        for group in np.split(idx,np.flatnonzero(np.diff(t[idx])>.1)+1):
            if len(group)<20:continue
            center=t[group].mean()
            w=abs(t-center)<.06
            if w.sum()<80:continue
            loss=np.maximum(.95-y[w],0)
            epoch=np.average(t[w],weights=loss)
            depth=1-np.median(y[w][abs(t[w]-epoch)<.004])
            events.append(dict(sector=sec,btjd=epoch,depth=depth))
    d=pd.DataFrame(events)
    # Resolve the alternating depths with separate intercepts for odd/even.
    d['cycle']=np.rint((d.btjd-d.btjd.iloc[0])/1.1722).astype(int)
    d['parity']=d.cycle%2
    X=np.column_stack([np.ones(len(d)),d.cycle/2,d.parity])
    t0,P,offset=np.linalg.lstsq(X,d.btjd,rcond=None)[0]
    d['oc_min']=(d.btjd-t0-d.cycle*P/2-d.parity*offset)*1440
    d.to_csv(RESULT/'hip_timings.csv',index=False,float_format='%.10f')
    print("HIP timing fit",P,t0,offset*1440,'minutes',len(d),'eclipses')
    print(d.groupby('parity').depth.agg(['mean','std','count']))
    return P,t0


def cen_period(data):
    # Refine the dominant frequency, count two minima per known orbit.
    t=np.concatenate([d.time.values for d in data.values()])
    y=np.concatenate([d.sap.values/np.median(d.sap)-1 for d in data.values()])
    t0=t.min()
    def cost(p,details=False):
        angle=2*np.pi*(t-t0)/p
        X=np.column_stack([np.ones(len(y)),np.cos(angle),np.sin(angle)])
        a,b,c=np.linalg.lstsq(X,y,rcond=None)[0]
        if details: return t0+p*(np.arctan2(c,b)+np.pi)/(2*np.pi)
        return np.mean((y-a-b*X[:,1]-c*X[:,2])**2)
    opt=minimize_scalar(cost,bounds=(.1967,.1972),method='bounded',options={'xatol':1e-10})
    print('V759 Cen double modulation period',2*opt.x)
    return 2*opt.x,cost(opt.x,True)


def image(row,period,t0):
    with fits.open(pixels(row)) as hd:
        d=hd[1].data
        w=WCS(hd[2].header,naxis=2)
        t=d['TIME']
        good=(d['QUALITY']==0)&np.isfinite(t)
        ph=abs(((t-t0)/period+.25)%.5-.25)
        if row.tic==HIP:
            inside=good&(ph<.006)
            outside=good&(ph>.03)&(ph<.06)
        else:
            inside=good&(ph<.035)
            outside=good&(ph>.215)
        diff=np.nanmedian(d['FLUX'][outside],axis=0)-np.nanmedian(d['FLUX'][inside],axis=0)
        aperture=(hd[2].data&2)>0
        field=neighbors(row)
        ra,dec=coords(field,np.nanmedian(t))
        x,y=w.world_to_pixel_values(ra.to_numpy(),dec.to_numpy())
        pos=np.column_stack([x,y])
        wd=pos[np.flatnonzero(field.Source==str(row.GaiaEDR3))[0]]
        binary=pos[0]  # brightest catalog object, checked by Gaia ID
        assert field.Source.iloc[0]=={HIP:'6645604928622813568',CEN:'6092654792945508096'}[row.tic]
        sep=np.hypot((ra.iloc[0]-ra[field.Source==str(row.GaiaEDR3)].iloc[0])*np.cos(np.deg2rad(dec.iloc[0])),
                     dec.iloc[0]-dec[field.Source==str(row.GaiaEDR3)].iloc[0])*3600
        yy,xx=np.indices(diff.shape)
        weights=np.where(diff>diff.max()*.08,diff,0)
        centroid=np.array([np.average(z,weights=weights) for z in (xx,yy)])
        return diff,aperture,wd,binary,centroid,sep


def main():
    table=[]
    fig=plt.figure(figsize=(11.7,8.2),dpi=150)
    gs=fig.add_gridspec(2,2,width_ratios=[1,2.15],left=.058,right=.962,top=.818,bottom=.125,wspace=.23,hspace=.44)
    fig.text(.045,.934,'Two eclipsing pairs in the wrong apertures',fontsize=21,weight='bold',color=INK)
    fig.text(.045,.888,'Both white dwarf light curves inherit eclipses from brighter neighbors. The lost light points back to each pair.',fontsize=11.6,color=INK)
    for ix,(tic,(neighbor,label,sectors)) in enumerate(PAIRS.items()):
        curves={s:paired(tic,s) for s in sectors}
        data={s:r[0] for s,r in curves.items()}
        period,t0=(hip_times if tic==HIP else cen_period)(data)
        selected=104 if tic==HIP else 102
        for s,(d,m) in curves.items():
            diff,ap,wd,binary,c,sep=image(target(tic,s),period,t0)
            rho=pearsonr(d.sap,d.neighbor).statistic if 'neighbor' in d else np.nan
            table.append(dict(tic=tic,sector=s,neighbor=neighbor,label=label,period=period,
                   separation_arcsec=sep,correlation=rho,crowd=m['crowd'],
                   flux_drop=1-np.quantile(d.sap,.01)/d.sap.median(),
                   centroid_wd_px=np.linalg.norm(c-wd),centroid_binary_px=np.linalg.norm(c-binary)))
            if s!=selected: continue
            ax=fig.add_subplot(gs[ix,0])
            ax.imshow(np.arcsinh(np.maximum(diff,0)/np.nanmax(diff)*30),origin='lower',cmap='magma')
            ax.contour(ap.astype(float),levels=[.5],colors=['#87a5bf'],linewidths=.85)
            ax.plot(*wd,'+',color=INK,ms=15,mew=4)
            ax.plot(*wd,'+',color='#60f4ff',ms=14,mew=2)
            ax.plot(*binary,'o',mfc='none',mec=INK,ms=15,mew=3.5,clip_on=False)
            ax.plot(*binary,'o',mfc='none',mec='white',ms=15,mew=1.5,clip_on=False,zorder=5)
            ax.set_title(f'Lost light  /  sector {s}',loc='left',weight='bold',color=INK,fontsize=11)
            ax.set_xticks([]); ax.set_yticks([])
            ax.text(.04,.93,f'{sep:.1f}″ apart',transform=ax.transAxes,color='white',va='top',fontsize=9,
                    bbox=dict(facecolor=INK,edgecolor='none',alpha=.76,pad=2))
            ax=fig.add_subplot(gs[ix,1])
            phase=((d.time-t0)/period+.22)%1-.22
            for key,color,txt in [('sap',TEAL,'White dwarf aperture'),('neighbor',ORANGE,'Binary aperture')]:
                nb=240 if tic==HIP else 100
                val,edges,_=binned_statistic(phase,d[key]/d[key].median(),statistic='median',bins=nb,range=(-.22,.78))
                mid=(edges[:-1]+edges[1:])/2
                ax.plot(mid,val,color=color,ls='-' if key=='sap' else '--',label=txt,lw=2.2)
            ax.set_xlim(-.22,.78)
            ax.set_title(f'TIC {tic}  /  {label}   ·   {period:.5f} days',loc='left',color=INK,fontsize=12,weight='bold')
            ax.set_ylabel("Flux / median",color=INK)
            ax.grid(axis='y',alpha=.18)
            ax.spines[['top','right']].set_visible(False)
            ax.tick_params(colors=INK)
            if ix==0: ax.legend(frameon=False,loc='lower center',ncol=1,fontsize=9)
            else: ax.set_xlabel('Orbital phase of the binary',color=INK)
    fig.text(.046,.031,'TESS difference images  •  cyan cross = white dwarf, white ring = binary, contour = aperture. Profiles share detector pixels.',color=INK,fontsize=10)
    fig.savefig(RESULT/'blends.png')
    plt.close(fig)
    frame=pd.DataFrame(table)
    print(frame.round(5).to_string(index=False))
    frame.to_csv(RESULT/'blends.csv',index=False,float_format='%.9g')


if __name__=='__main__':main()
