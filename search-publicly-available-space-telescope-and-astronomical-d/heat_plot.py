"""Figures based on the published numerical results."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.ticker import PercentFormatter
from astropy.time import Time
from heat_data import *
NAVY='#152f42'
TEAL='#00756c'
RED='#be461d'
BLUE='#487995'
MUTED='#627889'
PALE='#aac0cc'
plt.rcParams.update({'text.color':NAVY,'axes.labelcolor':NAVY,'axes.edgecolor':NAVY,'xtick.color':NAVY,
                     'ytick.color':NAVY,'font.size':10.5,'axes.spines.top':False,'axes.spines.right':False})


def read(name):return pd.read_csv(FIG/(name+'.csv'),dtype={'source_id':str,'GaiaEDR3':str})


def layout(fig,box,title):
    ax=fig.add_axes(box)
    ax.set_title(title,fontsize=12.5,weight='bold',loc='left',pad=10)
    ax.set_axisbelow(True)
    ax.grid(axis='y',alpha=.18)
    return ax


def signal():
    fig=plt.figure(figsize=(12,8.4),dpi=135)
    fig.text(.046,.921,'One star, two deep fades seen from the ground',weight='bold',fontsize=21)
    fig.text(.047,.871,'TIC 387516106    /    TESS caught the November 2023 event in progress. Gaia saw striking color changes years earlier.',fontsize=11)
    t=read('half_hours').query('sector==71')
    z=read('optical').query("filtercode=='zi'")
    a=layout(fig,[.093,.588,.86,.19],'TESS observations from October 18 to November 10, 2023')
    for _,d in t.groupby((t.utc.diff()>.05).cumsum()):
        a.plot(Time(d.utc.values,format='mjd').datetime,d.relative,lw=1.18,color=TEAL)
    a.set_ylabel('Light vs. median')
    a.set_ylim(.18,1.51)
    a.yaxis.set_major_formatter(PercentFormatter(1))
    a.xaxis.set_major_formatter(mdates.DateFormatter('%b %d'))
    a.axhline(1,color=MUTED,ls='--',lw=.85)
    a.axvspan(*Time([60256.5,60258.1],format='mjd').datetime,color=RED,alpha=.10)
    a.annotate('November 9',xy=(Time(60257.3,format='mjd').datetime,.345),
               xytext=(Time(60252.5,format='mjd').datetime,.35),weight='bold',color=RED,
               arrowprops=dict(arrowstyle='->',color=RED))
    b=layout(fig,[.093,.187,.374,.272],'Two telescopes saw the same fade')
    event=60257.331
    v=t[abs(t.utc-event)<.69]
    b.plot((v.utc-event)*24,v.relative,color=TEAL,lw=1.6,marker='.',ms=4,label='TESS, 30-minute bins')
    o=z[abs(z.mjd_mid-event)<.1]
    b.scatter((o.mjd_mid-event)*24,1-o.loss,marker='D',color=RED,s=40,zorder=4,label='ZTF, two exposures')
    b.set(xlim=(-16,16),ylim=(.15,1.47),xticks=np.arange(-16,17,4),xlabel='Hours from November 9, 07:56 UTC',ylabel='Light vs. median')
    b.yaxis.set_major_formatter(PercentFormatter(1))
    b.legend(loc='upper left',fontsize=9,frameon=False,ncol=2,handlelength=1.1,columnspacing=.75)
    c=layout(fig,[.573,.187,.379,.272],'Same brightness, different colors')
    g=read('gaia_epochs').query('accepted')
    u=g[abs(g.relative_ratio-1)<.05]
    c.errorbar(u.g_mag,u.color,yerr=u.color_err,fmt='o',color=BLUE,ecolor=PALE,
               capsize=0,ms=4.2,lw=.85)
    k=u[u.g_mag.between(17.09,17.10)]
    c.scatter(k.g_mag,k.color,marker='D',s=55,color=RED,zorder=4)
    c.plot(k.g_mag,k.color,lw=1,ls='--',color=RED)
    c.text(17.135,3.02,'2.06×',color=RED,weight='bold',fontsize=13)
    c.text(17.135,2.93,'in blue/red',color=RED,fontsize=9)
    c.set(ylim=(2.40,3.62),xlim=(16.13,17.57),xlabel='Gaia G magnitude (fainter to the right)',ylabel='Gaia BP − RP (mag)')
    fig.text(.048,.088,'ZTF measured a 74% loss in September 2022 and 71–72% in November 2023. The two November exposures are 41 seconds apart.',fontsize=10.2)
    fig.text(.048,.047,'The right panel shows 42 Gaia visits after quality and flux checks. Two highlighted visits are separated by about 302 days.',fontsize=10.2)
    fig.savefig(FIG/'fades.png')
    plt.close(fig)


def controls():
    fig=plt.figure(figsize=(12,6.7),dpi=135)
    fig.text(.046,.91,'Where did the extra infrared light come from?',fontsize=21,weight='bold')
    fig.text(.047,.84,'Nearby stars    /    31 infrared outliers and 31 comparisons selected for similar 22 micron brightness and uncertainty',fontsize=11)
    a=layout(fig,[.091,.26,.374,.45],'A shift can reveal a second source')
    x=read('positions')
    for flag,c,name in [(False,PALE,'Comparisons'),(True,TEAL,'Outliers')]:
        z=x[x.candidate==flag]
        a.scatter(z.sep3,z.sep4,c=c,s=29,label=name,alpha=.88,linewidths=0)
    for i,name,tx,ty in [(3778,'J025259',.048,5.9),(26210,'WT 584',2.85,.93)]:
        r=x[x.xrow==i].iloc[0]
        a.scatter(r.sep3,r.sep4,s=53,color=RED,zorder=4)
        a.annotate(name,xy=(r.sep3,r.sep4),xytext=(tx,ty),weight='bold',color=RED,
                   arrowprops=dict(arrowstyle='->',color=RED))
    a.set(xscale='log',yscale='log',xlabel='12 vs. 3.4 micron offset (arcsec)',
          ylabel='22 vs. 3.4 micron offset (arcsec)',xlim=(.034,17),ylim=(.08,19))
    a.set_xticks([.05,.1,.3,1,3,10],labels=['0.05','0.1','0.3','1','3','10'])
    a.set_yticks([.1,.3,1,3,10],labels=['0.1','0.3','1','3','10'])
    a.legend(loc='lower right',frameon=False,fontsize=9)
    b=layout(fig,[.559,.26,.395,.45],'J025259 varied for a decade')
    t=read('local_infrared')
    for band,label,c,marker in [('w1','3.4 microns',TEAL,'o'),('w2','4.6 microns',RED,'D')]:
        d=t.dropna(subset=[band])
        b.plot(Time(d.mjd.values,format='mjd').jyear,d[band],marker=marker,ms=4.6,
               lw=1.15,label=label,color=c)
    b.set(ylim=(.36,-.27),ylabel='Change vs. median (mag)',xlabel='NEOWISE observing year')
    b.axhline(0,lw=.7,ls='--',color=MUTED)
    b.legend(loc='lower right',frameon=False,fontsize=9)
    fig.text(.047,.111,'Positions come from separate fits in each band. A close match cannot exclude an unresolved background galaxy.',fontsize=10.4)
    fig.text(.047,.066,'On the right, brighter visits appear higher. J025259 varied more in both bands than any of the 24 local comparison stars.',fontsize=10.4)
    fig.savefig(FIG/'infrared_check.png')
    plt.close(fig)


if __name__=='__main__':
    signal()
    controls()
