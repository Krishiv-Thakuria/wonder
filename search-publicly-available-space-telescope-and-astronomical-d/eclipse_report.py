"""Reproduce optical timing, aperture checks and the independent IR fold."""
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from eclipse import plt,RESULT,INK,TEAL,ORANGE,CASES,shape
from eclipse_field import audit
from infrared import test,width_of


def plot(d,data,t0,p,imgs,a,tests):
    fig=plt.figure(figsize=(12.7,8.4),dpi=165)
    grid=fig.add_gridspec(2,4,left=.08,right=.965,bottom=.111,top=.792,
                         wspace=.45,hspace=.55,height_ratios=[1.35,1])
    fig.text(.05,.927,'A stellar eclipse seen in two kinds of light',color=INK,
             fontsize=23,weight='bold')
    fig.text(.05,.87,'A red star and a white dwarf share one TESS pixel. The infrared light is centered on the red star.',
             color=INK,fontsize=12.5)
    ax=fig.add_subplot(grid[0,:2])
    px=[]
    for (sec,tic),(t,y,err,m) in zip(CASES,data):
        x=((t-t0)/p+.5)%1-.5
        base=y[(abs(x)>.08)&(abs(x)<.17)].mean()
        px.append([x*p*1440,100*(1-y/base)])
    x,y=np.hstack(px)
    u=np.arange(-59,61,2)
    idx=np.digitize(x,u)
    for j in range(len(u)-1):
        yy=y[idx==j+1]
        ax.errorbar(u[j]+1,yy.mean(),yy.std()/np.sqrt(len(yy)),fmt='o',
                    ms=4,color=TEAL,capsize=1)
    ax.set(title='Visible light  •  TESS, four visits',ylabel='Light lost in aperture (%)',
           ylim=(6.2,-1),xlim=(-60,60),xlabel='Minutes from predicted eclipse')
    ir=fig.add_subplot(grid[0,2:])
    freq=width_of(d,p)
    x=a.phase*p*1440
    ir.scatter(x,a.w1_delta,s=28,alpha=.76,edgecolors='white',lw=.6,color=ORANGE,label='Single exposure')
    at=np.linspace(-100,100,500)
    depth=tests[(tests.strict)&(tests.band=='w1')].iloc[0].depth_mag
    ir.plot(at,depth*shape(at/(p*1440*freq)),color=INK,lw=2,label='Fixed optical timing')
    ir.set(title='Infrared  •  NEOWISE, 22 visits',ylabel='Fading at 3.4 μm (mag)',
           ylim=(.216,-.115),xlim=(-90,90),xlabel='Minutes from predicted eclipse')
    ir.legend(frameon=False,fontsize=9,loc='lower left')
    for axis in (ax,ir):
        axis.spines[['right','top']].set_visible(False)
        axis.axhline(0,color=INK,lw=.7,alpha=.4)
        axis.title.set_color(INK)
    fig.text(.05,.375,'Where TESS lost light',fontsize=15,fontweight='bold',color=INK)
    labels=['White dwarf','Red star','Lost light']
    colors=['#49ecff','#ff6692','white']
    markers=['o','s','+']
    handles=[Line2D([],[],marker=m,color=c,markerfacecolor='none',ls='none',ms=8,mew=1.6)
             for m,c in zip(markers,colors)]
    fig.legend(handles,labels,ncol=3,loc='center right',bbox_to_anchor=(.965,.38),
               facecolor=INK,edgecolor='none',framealpha=1,labelcolor='white',fontsize=10)
    for i,(meta,diff,pos,lost) in enumerate(imgs):
        sub=fig.add_subplot(grid[1,i])
        sub.imshow(diff,cmap='inferno',origin='lower',vmin=-.17,vmax=1.45,interpolation='nearest')
        x0,y0=pos[0]
        for j,(x,y) in enumerate([*pos[:2],lost]):
            sub.plot(x,y,marker=markers[j],mfc='none',mec=colors[j],ms=[12,10,8][j],mew=1.6)
        sub.set(xlim=(x0-2,x0+2),ylim=(y0-2,y0+2),xticks=[],yticks=[])
        sub.set_xlabel('Sector '+str(meta['sector']),color=INK)
    fig.text(.05,.024,'Brighter pixels lost more light. Each panel spans four pixels, about 84 arcseconds. The two stars are 3.4 arcseconds apart.',
             fontsize=10.2,color=INK)
    fig.savefig(RESULT/'eclipse.png')


def report():
    d,data,t0,p,parity,imgs,centers=audit()
    a,rows=test(d,t0,p)
    tests=pd.DataFrame(rows)
    tests.to_csv(RESULT/'infrared.csv',index=False,float_format='%.10g')
    detail=d.merge(parity,on=['tic','sector']).merge(centers,on=['tic','sector'])
    detail.to_csv(RESULT/'eclipse.csv',index=False,float_format='%.13g')
    # Sector 11 and sector 102 refer to *different* TICs in this blend.
    plot(d,data,t0,p,imgs,a,tests)


if __name__=='__main__':report()
