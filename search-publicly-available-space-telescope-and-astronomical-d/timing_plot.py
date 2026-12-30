"""Display true-period recovery as distinct from merely crossing a threshold."""
import numpy as np
import pandas as pd
from common import O
from controls import INK,ORANGE,TEAL,RESULT,plt

def draw():
    tests=pd.read_csv(RESULT/'timing.csv')
    d=pd.read_csv(RESULT/'timing_response.csv')
    a=np.load(O/'timing.npz')
    fig,axes=plt.subplots(1,2,figsize=(12.4,5.9),dpi=140,gridspec_kw={'width_ratios':[1.12,1]})
    fig.subplots_adjust(left=.076,right=.972,top=.745,bottom=.21,wspace=.30)
    fig.text(.042,.91,'Where a timing search can miss a signal',fontsize=21,color=INK,weight='bold')
    fig.text(.042,.836,'RE J0317−853     /     A yearly delay is hard to identify when most observations fall in the same season.',fontsize=12,color=INK)
    ax=axes[0]
    ax.plot(1/a['freq'],a['score'],lw=.85,color=TEAL)
    cut=tests.cut99.max()
    ax.axhline(cut,ls='--',lw=1.25,color=ORANGE)
    ax.text(4,cut+1,'1% global threshold',color=ORANGE,fontsize=10)
    ax.set_xscale('log')
    ax.set_xlim(3,1000)
    ax.set_ylim(0,cut+5)
    ax.set_ylabel('Improvement in weighted fit (Δχ²)')
    ax.set_xlabel('Trial period (days)')
    ax.spines[['top','right']].set_visible(False)
    ax.set_title('Observed timing residuals',color=INK,weight='bold',fontsize=12,loc='left',pad=10)
    ax=axes[1]
    data=d[d.delay_s.isin([1,2,3,4,5,7,10])].pivot(index='period_days',columns='delay_s',values='identified')
    from matplotlib.colors import LinearSegmentedColormap
    ax.imshow(data*100,aspect='auto',vmin=0,vmax=100,cmap=LinearSegmentedColormap.from_list('scale',['#f5f3eb','#6dc3bb',TEAL]))
    for y,row in enumerate(data.to_numpy()):
        for x,n in enumerate(row):
            ax.text(x,y,'%.0f'%(100*n),ha='center',va='center',fontsize=8.4,color='white' if n>.73 else INK)
    ax.set_xticks(range(len(data.columns)),['%g'%x for x in data.columns])
    ax.set_yticks(range(len(data.index)),['%g'%x for x in data.index])
    ax.set_xlabel('Injected delay semi-amplitude (s)')
    ax.set_ylabel('Period (days)')
    ax.set_title('Correct period recovered (%)',color=INK,weight='bold',fontsize=12,loc='left',pad=10)
    ax.spines[:].set_visible(False)
    for a in axes:a.tick_params(colors=INK)
    fig.text(.042,.045,'TESS   •   188 daily measurements. Each cell summarizes 10,000 simulated delays. White cells indicate poor recovery.',color=INK,fontsize=10)
    fig.savefig(RESULT/'timing.png')
    plt.close(fig)


if __name__=='__main__':draw()
