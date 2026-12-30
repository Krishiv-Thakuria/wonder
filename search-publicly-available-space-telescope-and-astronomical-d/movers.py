"""Test whether moving foreground objects can create paired apparent dips."""
from io import StringIO
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
from common import C,fetch
from controls import plt,INK,TEAL,ORANGE,RESULT
from field import target,pixels
from download import lightcurve
from scan import analyze,read

# Object IDs from a preliminary field lookup (SkyBoT, with a broad geocentric
# search for sector 98). The test below compares positions to JPL Horizons
# from the TESS spacecraft at every timestamp, with no fitted offset.
CASES=[(373261269,98,2068,'Dangreen'),(70402350,91,12791,'1995 UN4')]
HORIZ='https://ssd.jpl.nasa.gov/api/horizons.api'


def predict(num,jd,site='@-95'):
    path=C/f'jpl/{num}_{site}.txt'
    q={'format':'text','COMMAND':f"'{num};'",'CENTER':f"'{site}'",'MAKE_EPHEM':'YES',
       'EPHEM_TYPE':'OBSERVER','TLIST':"'"+','.join('%.9f'%x for x in jd)+"'",
       'QUANTITIES':"'1,3,9'",'ANG_FORMAT':'DEG','CSV_FORMAT':'YES','EXTRA_PREC':'YES'}
    text=fetch(path,HORIZ,params=q,interval=2.).read_text()
    raw=text.partition('$$SOE')[2].partition('$$EOE')[0]
    if not raw.strip(): raise ValueError(text[:300])
    tab=pd.read_csv(StringIO(raw),header=None)
    assert len(tab)==len(jd)
    return tab[[3,4,5,6,7]].to_numpy(float)


def centroid(df):
    # Find the brightest smoothed point anywhere on the stamp without
    # consulting the ephemeris. Remove a constant residual sky per image.
    a=df-np.nanmedian(df)
    a=np.nan_to_num(a)
    peak=gaussian_filter(a,.6)
    y,x=np.unravel_index(peak.argmax(),peak.shape)
    yy,xx=np.indices(df.shape)
    w=np.maximum(a,0)*((xx-x)**2+(yy-y)**2<=2**2)
    return np.average(xx,weights=w),np.average(yy,weights=w)


def extract(tic,s,num):
    row=target(tic,s)
    path=lightcurve(row['product'])
    events=analyze(path)['events']
    peak=max([e for e in events if e['sign']==-1],key=lambda e:e['score'])
    t0=peak['btjd']
    with fits.open(pixels(row)) as h:
        d=h[1].data
        w=WCS(h[2].header,naxis=2)
        t=d['TIME']
        dt=(t-t0)*24
        ok=(d['QUALITY']==0)&np.isfinite(t)
        ref=ok&(abs(dt)>4)&(abs(dt)<6)
        bg=np.nanmedian(d['FLUX'][ref],axis=0)
        stamps,obs,jd,hours=[],[],[],[]
        for hour in np.arange(-2,2.01,.5):
            group=ok&(abs(dt-hour)<.22)
            assert group.sum()>=6
            stamp=np.nanmedian(d['FLUX'][group],axis=0)-bg
            stamps.append(stamp-np.nanmedian(stamp))
            obs.append(centroid(stamp))
            # Undo the spacecraft-to-barycenter correction before querying JPL.
            b=np.median(t[group]-d['TIMECORR'][group])+2457000
            jd.append(Time(b,format='jd',scale='tdb').utc.jd)
            hours.append(np.median(dt[group]))
    sky=predict(num,jd)
    geo=predict(num,[jd[4]],'500@399')
    xp,yp=w.world_to_pixel_values(sky[:,0],sky[:,1])
    xo,yo=np.transpose(obs)
    ra,dec=w.pixel_to_world_values(xo,yo)
    dx=(ra-sky[:,0])*3600*np.cos(np.deg2rad(dec))
    dy=(dec-sky[:,1])*3600
    sep_geo=np.hypot((geo[0,0]-ra[4])*3600*np.cos(np.deg2rad(dec[4])),(geo[0,1]-dec[4])*3600)
    tab=pd.DataFrame(dict(tic=tic,sector=s,asteroid=num,peak_btjd=t0,dt_hr=hours,jd_utc=jd,
          x=xo,y=yo,x_jpl=xp,y_jpl=yp,ra=ra,dec=dec,ra_jpl=sky[:,0],dec_jpl=sky[:,1],
          residual_arcsec=np.hypot(dx,dy),geocenter_at_peak_arcsec=sep_geo))
    print(num,tab[['dt_hr','x','y','x_jpl','y_jpl','residual_arcsec']].round(2).to_string(index=False))
    print('Median separation (arcsec)',np.median(tab.residual_arcsec),'vs geocenter at peak',sep_geo)
    print('Bright and dim scores',peak['score'],[e['score'] for e in events if e['sign']==1][:2])
    return tab,stamps,events,path


def main(cases=CASES,stem='movers',ledger_name='mover_flux',title='Two false dips leave moving footprints'):
    frames=[]
    ledger=[]
    fig=plt.figure(figsize=(12,7.4+2.8*(len(cases)-2)),dpi=150)
    gs=fig.add_gridspec(len(cases),5,width_ratios=[1,1,1,.36,2.6],wspace=.14,hspace=.6,top=.765,bottom=.16,left=.046,right=.96)
    fig.text(.045,.915,title,color=INK,weight='bold',fontsize=22)
    fig.text(.045,.854,"A passing asteroid brightens the field and changes the estimated sky background. Both effects can mimic dips.",color=INK,fontsize=12)
    for r,(tic,s,num,name) in enumerate(cases):
        tab,stamps,events,path=extract(tic,s,num)
        frames.append(tab)
        for col,q in enumerate([1,4,7]):
            ax=fig.add_subplot(gs[r,col])
            vmax=max(np.nanmax(v) for v in stamps)
            ax.imshow(stamps[q],origin='lower',cmap='magma',vmin=-.05*vmax,vmax=vmax)
            ax.plot(tab.x_jpl,tab.y_jpl,ls='--',lw=.9,color='w',alpha=.6)
            ax.plot(tab.x_jpl[q],tab.y_jpl[q],marker='o',ms=18,mfc='none',mec='#62f4ff',mew=1.3)
            ax.set_xticks([]); ax.set_yticks([])
            ax.set_xlabel(['90 min before','Peak','90 min after'][col],color=INK,fontsize=10)
            if col==0:ax.set_title(f'({num}) {name}   /   TIC {tic}   ·   sector {s}',loc='left',weight='bold',fontsize=12,color=INK,pad=10)
        ax=fig.add_subplot(gs[r,4])
        m,t,c,ok,f,e=read(path)
        x=(t-tab.peak_btjd.iloc[0])*24
        mask=ok&(abs(x)<4.2)
        y=f[0]/np.median(f[0,ok&(abs(x)>4)&(abs(x)<6)])
        ax.plot(x[mask],y[mask],'.-',ms=3,lw=.85,color=TEAL)
        with fits.open(path) as h:
            bk=h[1].data['SAP_BKG'].astype(float)
        ref=ok&(abs(x)>4)&(abs(x)<6)
        for ev in events:
            center=(ev['btjd']-tab.peak_btjd.iloc[0])*24
            if abs(center)>4 or ev['score']<7.5: continue
            z=ok&(abs(x-center)<ev['k']/60)
            ledger.append(dict(tic=tic,sector=s,btjd=ev['btjd'],width_min=ev['k']*2,
                signed_score=ev['sign']*ev['score'],
                **{k:np.mean(v[z])-np.median(v[ref]) for k,v in [('sap',f[0]),('sky',bk),('sum',f[0]+bk)]}))
        ax.axhline(1,ls='--',lw=.8,color=INK,alpha=.6)
        for ev in [e for e in events if e['sign']==1 and e['score']>=7.5]:
            center=(ev['btjd']-tab.peak_btjd.iloc[0])*24
            if abs(center)<4:
                ax.axvspan(center-ev['k']/60,center+ev['k']/60,color=ORANGE,alpha=.13)
        ax.set_xlim(-4.2,4.2)
        ax.set_ylabel('Relative light',color=INK)
        ax.set_xlabel('Hours from peak',color=INK)
        ax.tick_params(colors=INK)
        ax.spines[['top','right']].set_visible(False)
        ax.set_title('Aperture flux',loc='left',weight='bold',fontsize=12,color=INK)
    fig.text(.045,.042,'TESS difference images  •  cyan circles mark JPL predictions from the spacecraft. Shading marks flagged dips in the search.',fontsize=10.5,color=INK)
    fig.savefig(RESULT/(stem+'.png'))
    plt.close(fig)
    pd.DataFrame(ledger).to_csv(RESULT/(ledger_name+'.csv'),index=False,float_format='%.10g')
    pd.concat(frames).to_csv(RESULT/(stem+'.csv'),index=False,float_format='%.10f')


if __name__=='__main__': main()
