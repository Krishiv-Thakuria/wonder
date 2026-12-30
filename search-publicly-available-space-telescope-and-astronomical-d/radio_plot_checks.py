"""Display the on/off-target and simultaneous-beam checks in measured units."""
from radio_figures import FIG, INK, EMBER, JADE, MIST, np, plt, read, style


def plot():
    t=read('off_source').query('group==1368')
    b=read('nov5_followup').query('scan==1')
    fig=plt.figure(figsize=(12.7,6.65),dpi=145)
    fig.text(.046,.91,'What happened when the telescope looked away?',fontsize=21,weight='bold')
    fig.text(.047,.834,'Two tests for interference in public Breakthrough Listen observations',fontsize=12)
    left=fig.add_axes([.084,.26,.385,.444])
    style(left,'AF Lep   /   1,495.983 MHz')
    a=t.panel.to_numpy()
    y=t.track-t.control_median
    left.bar(a,y,color=[JADE if k%2 else EMBER for k in a],width=.62)
    left.scatter(a,t.control_max-t.control_median,s=30,marker='D',color=INK,zorder=4,label='Brightest shifted track')
    left.set(xticks=a,xticklabels=['On','Off','On','Off','On','Off'],ylim=(0,104),
             xlabel='Successive telescope pointings',ylabel='Brightness above nearby tracks (pixel units)')
    left.legend(frameon=False,loc='upper right',fontsize=10)
    right=fig.add_axes([.574,.26,.38,.444])
    style(right,'3I/ATLAS   /   1,536.475 MHz')
    right.axvspan(-4.7833,4.7833,color=JADE,alpha=.11,lw=0)
    for dx,g in b.groupby(b.offset_hz.round(3)):
        y=np.arange(1,len(g)+1)
        right.scatter(np.repeat(dx,len(g)),y,s=29,color=EMBER if dx==0 else JADE,edgecolors='white',linewidths=.5)
        if dx==0:continue
        right.text(dx,len(g)+1.2,str(len(g)),ha='center',weight='bold',color=EMBER if dx==0 else JADE)
    right.annotate('Target beam',xy=(0,1),xytext=(-5,18),arrowprops=dict(arrowstyle='->',color=EMBER),
                      color=EMBER,fontsize=10,weight='bold')
    right.set(xlim=(-8,53),ylim=(0,36),xticks=[0,10,20,30,40,50],
              xlabel='Offset from the target line (Hz)',ylabel='Number of beams')
    fig.text(.047,.126,'Left   /   The faint track continues in off-target panels. Brightness comes from a published plot and measures display contrast only.',fontsize=10)
    fig.text(.047,.078,'Right   /   Each dot marks the nearest detection in one beam. Only the target fell inside the shaded ±4.8 Hz window.',fontsize=10)
    fig.text(.047,.035,'All 63 other beams had hits within 47 Hz. No beam matched the predicted frequency in the next scan.',fontsize=10)
    fig.savefig(FIG/'away.png')
    plt.close(fig)


if __name__=='__main__':plot()
