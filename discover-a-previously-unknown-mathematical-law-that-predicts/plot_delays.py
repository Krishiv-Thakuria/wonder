from plot_controls import plt,INK,BLUE,OCHRE,GRAY,PAPER,DEST,np,pd

def horizons():
    fig,axes=plt.subplots(2,1,figsize=(10.3,7.4),sharex=True)
    fig.subplots_adjust(left=.124,right=.949,top=.766,bottom=.143,hspace=.5)
    fig.text(.05,.922,'A short-lived spatial effect and a daily signal',fontsize=19,weight='bold')
    fig.text(.05,.868,'Each delay gets its own fit using development data. Predictions use only the original history.',color=GRAY,fontsize=10.5)
    for ax,model,title in zip(axes,['stack','all'],['Adding the return term to the strong model','Adding daily bearing differences as well']):
        ax.set_title(title,loc='left',pad=8,fontsize=11)
        ax.axhline(0,color=GRAY,lw=.7)
        for n in [0,24,48]:
            ax.axvline(n,color='#A8BBC4',lw=.9,ls='--')
        for split,color in [('test',BLUE),('reserve',OCHRE)]:
            a=pd.read_csv(f'results/{split}_horizon_stats.csv')
            d=a[a.model==model].sort_values('scenario')
            ax.plot(d.scenario,d.gain*1000,'o-',ms=3,lw=1.6,label=split.title(),color=color)
            ax.fill_between(d.scenario,1000*d.lo,1000*d.hi,color=color,alpha=.1)
        ax.set_ylabel('Gain × 1,000',labelpad=6)
        ax.tick_params(length=0,pad=6)
        ax.set_xlim(-.8,48.8)
        ax.set_xticks(np.arange(0,49,4))
    axes[0].legend(frameon=False)
    axes[-1].set_xlabel('Delay before the scored step, in nominal sampling intervals',labelpad=8)
    fig.text(.05,.034,'Many tracks use hourly samples. Bands show pointwise 95% cluster intervals. Coverage varies by delay.',color=GRAY,fontsize=9)
    fig.savefig(DEST/'delays.png')
    plt.close(fig)

if __name__=='__main__':
    DEST.mkdir(exist_ok=True)
    horizons()
