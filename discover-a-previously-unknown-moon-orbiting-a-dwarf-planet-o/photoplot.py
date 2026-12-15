"""Compare the color-dependent shift with the directions from the image fits."""
import os,sys
os.environ.setdefault('MPLCONFIGDIR',os.path.abspath('data/mpl'))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def plot(path):
    data=[s.split() for s in open(path) if not s.startswith('exclude')]
    ink='#142e37'
    fig,axes=plt.subplots(1,2,figsize=(10,6.3),facecolor='#f7f6f0')
    fig.subplots_adjust(left=.085,right=.965,bottom=.245,top=.78,wspace=.16)
    fig.text(.052,.91,'The center of light shifts toward the candidate',fontsize=18,weight='bold',color=ink)
    fig.text(.053,.854,'Position at 2.91–3.05 μm relative to 3.40–3.65 μm    •    North up, east left    •    Milliarcseconds',fontsize=11,color=ink)
    for j,(ax,kind,name,color,angle) in enumerate(zip(axes,['prism','grating'],['2004NT33','jw04627-o002'],['#126885','#be4d21'],[185.8,20.1])):
        ax.set(xlim=(22,-22),ylim=(-22,22),aspect='equal')
        ax.set_xticks([20,10,0,-10,-20]);ax.set_yticks([-20,-10,0,10,20])
        ax.spines[:].set_visible(False)
        ax.grid(alpha=.17)
        ax.axhline(0,color='#829499',linewidth=.7)
        ax.axvline(0,color='#829499',linewidth=.7)
        th=np.deg2rad(angle)
        ax.plot([0,22*np.sin(th)],[0,22*np.cos(th)],'--',color=ink,lw=1.5)
        for row in data:
            u,v=map(float,row[4:6])
            if row[0]==kind:
                if row[1].startswith(name):
                    ax.annotate('',(u,v),(0,0),arrowprops=dict(arrowstyle='-|>',color=color,lw=2.6,mutation_scale=18))
                else:ax.scatter(u,v,s=23,color='#94a3aa',alpha=.8)
            if row[0]=='exposure' and row[1].startswith(['jw02418','jw04627'][j]):
                ax.scatter(u,v,s=50,facecolors='none',edgecolors=color,lw=1.5)
        ax.set_title(['2022    /    PRISM','2024    /    G395M'][j],color=ink,weight='bold',pad=9)
    fig.text(.052,.144,'Arrows show the shift for NT33. The dashed ray points toward the source fitted at 3.4–4.1 μm.',fontsize=10.5,color=ink)
    fig.text(.052,.095,'Rings show individual exposures passing the quality cuts. Gray dots show other targets in each program.',fontsize=10,color=ink)
    fig.text(.052,.049,'The centroid uses a fixed Gaussian window. Optical effects can also produce shifts in individual targets.',fontsize=9.5,color='#4b606a')
    fig.savefig('photocenter.png',dpi=130)
if __name__=='__main__':plot(sys.argv[1])
