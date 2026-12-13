"""Two-axis measurement error stress test. Requires only aggregate CSVs."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

fig,axes=plt.subplots(1,2,figsize=(10,5),sharey=True)
ink='#173246'
fig.patch.set_facecolor('#ffffff')
colors=['#10777a','#bb471f','#655799']
legend=[]
for i,(ax,split) in enumerate(zip(axes,['test','reserve'])):
    d=pd.read_csv(f'results/{split}_noise_stats.csv')
    d['x']=d.scenario.str[:-1].astype(int)
    ax.axhline(0,color=ink,lw=.9)
    ax.set_title(split.capitalize(),loc='left',fontsize=13,weight='bold',color=ink,pad=12)
    for j,(name,lab) in enumerate(zip(['shared_field','split_field','recorded_field'],
                                     ['Same added error','Independent start error','Original recorded target'])):
        a=d[d.model==name].sort_values('x')
        artist=ax.errorbar(np.arange(3)+(j-1)*.17,a.gain,
                           yerr=[a.gain-a.lo,a.hi-a.gain],fmt=['o','s','^'][j],
                           color=colors[j],markersize=6,linewidth=1.4,capsize=3,label=lab)
        if i==0:
            legend.append(artist)
    ax.set_xticks([0,1,2],['10 m','50 m','100 m'])
    ax.set_xlim(-.42,2.42)
    ax.set_ylim(-.16,.085)
    ax.set_yticks([-.15,-.10,-.05,0,.05])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors=ink)
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#d7dfe0',lw=.7)
axes[0].set_ylabel('Reduction in squared heading error',color=ink,labelpad=10)
fig.subplots_adjust(left=.105,right=.97,top=.76,bottom=.24,wspace=.12)
fig.text(.105,.925,'A shared location error can make the forecast look better',fontsize=17,
         color=ink,weight='bold')
fig.legend(handles=legend,ncol=3,frameon=False,loc='upper left',bbox_to_anchor=(.089,.898),
           labelcolor=ink,handletextpad=.4,columnspacing=1.6,fontsize=11)
fig.text(.54,.125,'Added standard deviation per coordinate',ha='center',color=ink,fontsize=11)
fig.text(.105,.045,'The return term helps above zero. Bars show 95% cluster intervals after averaging 16 draws.',
         fontsize=10,color='#49616c')
Path('figures').mkdir(exist_ok=True)
fig.savefig('figures/error.png',dpi=155)
