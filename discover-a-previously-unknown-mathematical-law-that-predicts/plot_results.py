"""Plot held-out comparisons, time-shift controls and heterogeneity."""
from plot_controls import plt,INK,BLUE,OCHRE,GRAY,PAPER,DEST,np,pd
from inference import collapse
SPLITS=['test','reserve']

def contrasts():
    fig,ax=plt.subplots(figsize=(10.0,6.1))
    fig.subplots_adjust(left=.34,right=.95,bottom=.19,top=.74)
    fig.text(.045,.91,'Older positions help predict the next heading',fontsize=19,weight='bold')
    fig.text(.045,.845,'Gains disappear when a full step separates the observations from the predicted displacement.',color=GRAY,fontsize=10.6)
    pairs=[('main','field','local','Added to local motion'),('main','stack','strong','Added to the stronger model'),
           ('past100','stack','strong','Past three steps over 100 m'),('long','stack','strong','All four steps over 100 m'),
           ('double','stack','strong','Twice the time between fixes'),('gap','stack','strong','One-step gap before target')]
    y=np.arange(len(pairs))
    ax.set_yticks(y,[q[-1] for q in pairs])
    for k in [0,1,5]:
        ax.axhspan(k-.46,k+.46,color='#E9EFF1',zorder=-5)
    ax.axvline(0,color=INK,lw=1.)
    for split,offset,c,mark in [('test',-.14,BLUE,'o'),('reserve',.14,OCHRE,'D')]:
        d=pd.read_csv(f'results/{split}_inference.csv').set_index(['scenario','model','reference'])
        rows=d.loc[[x[:3] for x in pairs]]
        ax.errorbar(rows.gain*1000,y+offset,xerr=np.array([rows.gain-rows.lo,rows.hi-rows.gain])*1000,
                    fmt=mark,color=c,ms=6,capthick=1,capsize=3,label=split.title())
    ax.legend(frameon=False,loc='upper left',fontsize=10)
    ax.set_xlabel('Reduction in squared heading error × 1,000',labelpad=9)
    ax.set_ylim(len(y)-.5,-.5)
    ax.tick_params(length=0,pad=8)
    fig.text(.045,.047,'Bars show 95% cluster bootstrap intervals. Each source/species group carries equal weight. Positive values favor the term.',color=GRAY,fontsize=9)
    fig.savefig(DEST/'transfer.png')
    plt.close(fig)

def taxa():
    frames=[]
    for s in SPLITS:
        f=pd.read_csv(f'results/{s}_main.csv').query("scenario=='main'").copy()
        f['split']=s
        frames.append(f)
    d=pd.concat(frames)
    d['gain']=d.strong-d['stack']
    d['local_gain']=d.local-d.field
    z=d.groupby(['split','category','species','study'])[['gain','local_gain']].mean().reset_index()
    z.to_csv('results/table_gains.csv',index=False,float_format='%.10g')
    labels={'B<650':'Birds, shorter range','B>650':'Birds, longer range',
            'M<25':'Mammals, shorter range','M>25':'Mammals, longer range',
            'Marine':'Marine','Rept.':'Terrestrial reptiles'}
    fig,ax=plt.subplots(figsize=(10,5.75))
    fig.subplots_adjust(left=.298,right=.95,bottom=.17,top=.76)
    fig.text(.045,.91,'The return effect varies among studies',fontsize=19,weight='bold')
    fig.text(.045,.844,'Each point shows the change from adding the term to the strong spatial and switching model.',color=GRAY,fontsize=10.7)
    rng=np.random.default_rng(627)
    for i,(key,label) in enumerate(labels.items()):
        if i%2==0:
            ax.axhspan(i-.47,i+.47,color='#E9EFF1',zorder=-3)
        for split,c,marker,dy in zip(SPLITS,[BLUE,OCHRE],['o','D'],[-.14,.14]):
            a=z[(z.category==key)&(z.split==split)]
            ax.scatter(a.gain*1000,i+dy+rng.uniform(-.1,.1,len(a)),s=31,c=c,marker=marker,
                       edgecolors=PAPER,linewidths=.55,alpha=.89,label=split.title() if i==0 else None)
    ax.legend(loc='lower right',frameon=False)
    ax.axvline(0,color=INK,lw=1,zorder=-1)
    ax.set_yticks(range(len(labels)),list(labels.values()))
    ax.set_ylim(len(labels)-.5,-.5)
    ax.set_xlabel('Reduction in squared heading error × 1,000',labelpad=9)
    ax.tick_params(length=0,pad=8)
    fig.text(.045,.038,'Groups follow the MoveBench catalog. The 90 tables share 52 source/species clusters.',color=GRAY,fontsize=9)
    fig.savefig(DEST/'taxa.png')
    plt.close(fig)

def daily():
    fig,ax=plt.subplots(figsize=(10,5.9))
    fig.subplots_adjust(left=.115,right=.95,bottom=.185,top=.775)
    fig.text(.045,.911,'The time of the previous visit matters',fontsize=19,weight='bold')
    fig.text(.045,.843,'Past bearings near the same time of day help most. Shifting those times weakens the prediction.',color=GRAY,fontsize=10.6)
    x=np.arange(-8,9)
    for s,c,mark in zip(SPLITS,[BLUE,OCHRE],['o','D']):
        d=pd.read_csv(f'results/{s}_daily_stats.csv').query("reference=='stack'").set_index('model')
        z=d.loc[[f'phase{i}' for i in x]]
        ax.plot(x,1000*z.gain,color=c,marker=mark,ms=4.5,label=s.title())
        ax.fill_between(x,1000*z.lo,1000*z.hi,color=c,alpha=.1)
    ax.axhline(0,color=INK,lw=.85)
    ax.set_xticks(x)
    ax.tick_params(length=0,pad=7)
    ax.set_xlabel('Offset from the matched time on prior days, in approximately hourly steps',labelpad=9)
    ax.set_ylabel('Error reduction × 1,000',labelpad=8)
    ax.legend(frameon=False,loc='upper left')
    fig.text(.045,.04,'Bands show pointwise 95% cluster bootstrap intervals. The reference already includes the multi-lag return term.',color=GRAY,fontsize=9)
    fig.savefig(DEST/'clock.png')
    plt.close(fig)

if __name__=='__main__':
    import sys
    DEST.mkdir(exist_ok=True)
    for plot in sys.argv[1:] or ['contrasts','taxa','daily']:
        {'contrasts':contrasts,'taxa':taxa,'daily':daily}[plot]()
