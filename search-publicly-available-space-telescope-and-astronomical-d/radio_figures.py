"""Plots of the tests, including false positives and missing information."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter
from radio_data import FIG,OUT

INK='#162e43'
JADE='#00756f'
EMBER='#bf4824'
MIST='#a9bcc7'
plt.rcParams.update({'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':INK,
           'xtick.color':INK,'ytick.color':INK,'font.size':10.5,
           'axes.spines.top':False,'axes.spines.right':False})


def style(a,title):
    a.set_title(title,loc='left',pad=13,fontsize=13,weight='bold',color=INK)
    a.set_axisbelow(True)
    a.grid(axis='y',alpha=.21)
    a.tick_params(length=3)


def read(k):return pd.read_csv(FIG/(k+'.csv'))


def stars():
    host=read('planet_hosts')
    pick=host[host.motion&host.solo]
    assert len(pick)==1
    family=read('clock_families').query("source=='HIP25486'").sort_values('n')
    fig=plt.figure(figsize=(12.7,6.6),dpi=145)
    fig.text(.046,.907,'One radio line passed both filters. It had company.',fontsize=22,weight='bold')
    fig.text(.047,.836,'Green Bank Telescope   /   AF Lep   /   Five lines from the same pointing fit one repeating frequency pattern.',fontsize=12)
    ax=fig.add_axes([.081,.255,.38,.448])
    style(ax,'Why the line stood out')
    q=host[host.mjd.notna()]
    counts=[len(q),q.motion.sum(),len(pick)]
    ys=[2,1,0]
    ax.grid(False)
    for i,y in enumerate(ys):
        value=counts[i]
        ax.text(.002,y+.27,['Events with usable times','Drift close to the prediction','Also isolated from other fields'][i],fontsize=11,va='bottom')
        ax.barh(y,np.log10(value+1),height=.25,color=[MIST,JADE,EMBER][i])
        ax.text(np.log10(value+1)+.08,y,f'{value:,}',weight='bold',fontsize=12,va='center')
    ax.set(xlim=(0,3.82),ylim=(-.42,2.68),xticks=[],yticks=[])
    ax.spines[['left','bottom']].set_visible(False)
    ax.set_xlabel('Bar lengths use log₁₀(count + 1)',fontsize=9.5)
    b=fig.add_axes([.574,.255,.375,.448])
    style(b,'How closely the frequencies line up')
    b.axhline(0,lw=1,color=INK,alpha=.7)
    for r in family.itertuples():
        special=r.group==1368
        color=EMBER if special else JADE
        b.scatter(r.n,r.residual_hz,s=66,c=color,zorder=3)
        b.text(r.n+(5 if r.n!=1725 else -4),r.residual_hz+.23,str(int(r.n)),ha='left' if r.n!=1725 else 'right',color=color,weight='bold')
    b.set(xlim=(1470,1745),ylim=(-5,5),xlabel='Integer multiple of 999,988.846 Hz',ylabel='Observed minus fitted frequency (Hz)')
    b.annotate('1,495.983314 MHz',xy=(1496,.42),xytext=(1479,-2.95),color=EMBER,
               arrowprops=dict(arrowstyle='->',color=EMBER),fontsize=10,weight='bold')
    fig.text(.047,.092,'In 5,723 of 20,000 tests with the predicted accelerations shuffled between visits, at least one line passed both filters.',fontsize=11)
    fig.text(.047,.047,'The pattern is consistent with interference. These events had already been rejected in the original Breakthrough Listen analysis.',fontsize=10)
    fig.savefig(FIG/'host_test.png')
    plt.close(fig)


def track():
    a=read('neighbors').query('mhz==984').drop_duplicates('scan')
    q=read('time_shifts')
    fig=plt.figure(figsize=(12.7,6.7),dpi=145)
    fig.text(.044,.91,'The 984 MHz line stopped following the prediction',fontsize=22,weight='bold')
    fig.text(.045,.835,'MeerKAT   /   November 27, 2025   /   A search for a steady radio tone moving with 3I/ATLAS',fontsize=12)
    left=fig.add_axes([.084,.257,.39,.442])
    style(left,'The measured drift reversed')
    t=(a.utc_mjd-61006)*24
    left.plot(t,a.expected,lw=2,color=JADE,label='Predicted for the comet')
    left.fill_between(t,a.expected-.01009,a.expected+.01009,color=JADE,alpha=.14,lw=0)
    left.scatter(t,a.rate,s=35,color=INK,label='Nearby detections',zorder=3)
    ix=a.scan.isin([20,21,25])
    left.scatter(t[ix],a.rate[ix],s=85,facecolors='none',edgecolors=EMBER,lw=1.9,zorder=4,label='Three matching scans')
    left.set(xlabel='Time (UTC)',ylabel='Frequency drift (Hz/s)',xticks=range(2,8),ylim=(-.15,.245))
    left.set_xticklabels([f'{n:02d}:00' for n in range(2,8)])
    left.axhline(0,color=INK,lw=.7,alpha=.6)
    left.legend(loc='upper left',frameon=False,fontsize=9)
    b=fig.add_axes([.569,.257,.386,.442])
    style(b,'Wrong times often matched just as well')
    r=q[abs(q.offset_min)>=60].scans_8Hz.value_counts().sort_index()
    b.bar(r.index,r,color=[MIST,MIST,EMBER,EMBER],width=.64)
    for k,n in r.items():b.text(k,n+10,str(n),ha='center',weight='bold')
    b.set(xlabel='Most scans matching within 8 Hz',ylabel='Number of shifted timelines',xticks=range(1,5),ylim=(0,640))
    fig.text(.045,.091,'The correct timing produced a three-scan match. Shifting the predicted motion by one to twelve hours did as well or better 593 times out of 1,322.',fontsize=10.4)
    fig.text(.045,.045,'The shaded band allows two drift bins. Dots show detections in a selected frequency interval. They need not all come from the same source.',fontsize=10)
    fig.savefig(FIG/'motion_test.png')
    plt.close(fig)


def sky():
    p=read('pointing')
    q=p[p.utc.str.startswith('2025-12-19')].iloc[0]
    fig=plt.figure(figsize=(12.6,6.6),dpi=145)
    fig.text(.047,.91,'The December sky coordinates need a second check',fontsize=21,weight='bold')
    fig.text(.048,.832,'Public MeerKAT hit metadata compared with JPL Horizons positions for 3I/ATLAS',fontsize=12)
    ax=fig.add_axes([.082,.238,.362,.47])
    style(ax,'Offset of the Atlas label by date')
    for i,(k,d) in enumerate(p.groupby(p.utc.str[:10])):
        x=i+np.linspace(-.13,.13,len(d))
        ax.scatter(x,d.sep_deg,s=23,color=JADE if i!=5 else EMBER,zorder=3)
    ax.set(yscale='log',ylabel='Angular separation (degrees)',ylim=(.001,26),xticks=range(6),xlim=(-.45,5.5))
    ax.set_xticklabels(['Nov 5','Nov 18','Nov 19','Nov 21','Nov 27','Dec 19'],rotation=25,ha='right')
    ax.set_yticks([.001,.01,.1,1,10],labels=['0.001','0.01','0.1','1','10'])
    b=fig.add_axes([.55,.238,.404,.47])
    style(b,'December 19 at 05:20 UTC')
    m=pd.read_csv(OUT/'2025_12.csv').drop_duplicates(['ra','dec'])
    b.scatter(m.ra*15,m.dec,s=10,c=MIST)
    b.plot([q.nominal_ra,q.jpl_ra],[q.nominal_dec,q.jpl_dec],color=MIST,ls='--',lw=1,zorder=0)
    b.scatter(q.nominal_ra,q.nominal_dec,c=EMBER,s=55)
    b.scatter(q.jpl_ra,q.jpl_dec,c=JADE,marker='*',s=155)
    b.text(q.nominal_ra-.2,2.58,'Atlas label',color=EMBER,weight='bold')
    b.text(q.jpl_ra+.55,7.62,'Comet position',ha='right',color=JADE,weight='bold')
    b.text(167.7,5.83,'10.60°',weight='bold')
    b.set(xlim=(173.4,159.9),ylim=(2.1,8.4),xlabel='Right ascension (degrees)',ylabel='Declination (degrees)')
    fig.text(.048,.086,'The Atlas label fits the December 10 track. Grey points mark archived beam coordinates across December 19.',fontsize=10.7)
    fig.text(.048,.042,'Coordinates can be stale even when tracking is correct. The actual telescope pointing and beam delays must be checked separately.',fontsize=10.3)
    fig.savefig(FIG/'pointing.png')
    plt.close(fig)


if __name__=='__main__':
    stars()
    track()
    sky()
