"""Rebuild the control and parameter-sensitivity figures from aggregate CSVs."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import pandas as pd
import numpy as np

INK='#16344A'
BLUE='#116D91'
OCHRE='#C45226'
GRAY='#4A6070'
PAPER='#FAFAF7'
plt.rcParams.update({'font.size':10,'text.color':INK,'axes.labelcolor':INK,'axes.titlecolor':INK,
                     'xtick.color':GRAY,'ytick.color':GRAY,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.spines.left':False,'axes.spines.bottom':False,'figure.facecolor':PAPER,'axes.facecolor':PAPER,
                     'font.family':'DejaVu Sans','axes.titleweight':'bold','savefig.dpi':160})
DEST=Path('figures')

def controls():
    d=pd.read_csv('results/nulls.csv')
    base=d.query("scenario=='main'").set_index('case')
    gap=d.query("scenario=='gap'").set_index('case')
    labels={'jitter_only':'Stationary + location error','OU2':'Fast return to a center','OU8':'Moderate return to a center',
            'OU32':'Slow return to a center','OU128':'Very slow return to a center','OU32_noise':'Slow return + error',
            'inertial_OU':'Inertia + center','box':'Reflecting square','box_persistent':'Inertia + reflecting square',
            'brownian':'Free random walk','brownian_noise':'Free walk + error','persistent':'Correlated velocity',
            'persistent_noise':'Correlated velocity + error','rough':'Subdiffusive Gaussian walk','smooth':'Superdiffusive Gaussian walk',
            'daily_center':'Daily circular path'}
    fig,axes=plt.subplots(1,2,figsize=(11.6,7.3),sharey=True)
    fig.subplots_adjust(top=.785,bottom=.15,left=.256,right=.96,wspace=.115)
    fig.text(.035,.935,'When movement looks like a return',fontsize=21,weight='bold')
    fig.text(.035,.884,'None of these simulated animals consults its past locations. Positive values favor the return term.',color=GRAY,fontsize=11)
    y=np.arange(len(labels))
    for ax,v,title in zip(axes,['field_vs_local','stack_vs_strong'],['Added to local motion','Added to motion, states and centers']):
        ax.set_title(title,loc='left',pad=13,fontsize=11)
        ax.axvline(0,color=INK,lw=1.)
        ax.set_yticks(y,list(labels.values()))
        ax.tick_params(length=0,pad=6)
        for i in range(0,len(y),2):
            ax.axhspan(i-.5,i+.5,color='#EAF0F2',zorder=-5)
        for df,c,marker,dy,name in [(base,BLUE,'o',-.14,'Next step'),(gap,OCHRE,'D',.14,'After a gap')]:
            a=df.loc[list(labels)]
            ax.errorbar(a[v],y+dy,xerr=1.96*a[v+'_se'],fmt=marker,color=c,ms=4.7,lw=1.2,label=name)
        ax.set_xlabel('Reduction in squared heading error',labelpad=9)
        ax.set_ylim(len(labels)-.5,-.5)
    axes[0].set_xlim(-.21,.15)
    axes[1].set_xlim(-.10,.04)
    axes[1].legend(frameon=False,ncol=2,loc='lower right',bbox_to_anchor=(1.,-.225),fontsize=9)
    fig.text(.035,.028,'Each point averages 100 tracks of 3,000 fixes. Bars show ±1.96 Monte Carlo standard errors.',color=GRAY,fontsize=9)
    fig.savefig(DEST/'controls.png')
    plt.close(fig)

def profiles():
    d=pd.read_csv('profile.csv')
    fig,ax=plt.subplots(figsize=(9.7,5.5))
    fig.subplots_adjust(left=.12,right=.95,top=.76,bottom=.20)
    fig.text(.04,.905,'Several distance scales give similar forecasts',fontsize=19,weight='bold')
    fig.text(.04,.845,'Development data only. Each curve uses a different distance penalty and its best radius at each exponent.',color=GRAY,fontsize=10)
    for shape,c in zip([.5,1,2,4],[BLUE,OCHRE,'#6B7789','#8B78AE']):
        sub=d[d['shape']==shape].groupby('exponent').gain.max()
        ax.plot(sub.index,sub*1000,marker='o',color=c,lw=2,label=f'{shape:g}')
    ax.set_ylabel('Error reduction × 1,000')
    ax.set_xlabel('Lag exponent in the distance scale',labelpad=9)
    ax.set_xticks(sorted(d.exponent.unique()))
    ax.grid(axis='y',color='#D2DEE2')
    ax.tick_params(length=0,pad=7)
    ax.legend(title='Penalty power',ncol=4,loc='lower center',frameon=False)
    fig.text(.04,.03,'Groups were held out in turn. Scores are for exploring model shape and overstate performance after selection.',color=GRAY,fontsize=9)
    fig.savefig(DEST/'profile.png')
    plt.close(fig)

if __name__=='__main__':
    DEST.mkdir(exist_ok=True)
    controls()
    profiles()
