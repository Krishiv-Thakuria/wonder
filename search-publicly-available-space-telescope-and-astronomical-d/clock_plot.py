"""Visual summary of the two eclipse follow-ups and IR validation."""
from clock_checks import *
from infrared import wise,fit


def panel(ax,entry):
    r,diff=entry
    ax.imshow(diff,origin='lower',cmap='inferno',interpolation='nearest',
              vmin=-.04*r['peak'],vmax=1.12*r['peak'])
    ax.plot(r['wd_x'],r['wd_y'],'o',ms=14,mfc='none',mew=2,mec='#00efff')
    ax.plot(r['src_x'],r['src_y'],'s',ms=13,mfc='none',mec='#23313c',mew=1.6)
    ax.plot(r['x'],r['y'],'+',color='#23313c',ms=8,mew=1.7)
    ax.set(xlim=(1.5,7.5),ylim=(1.5,7.5),xticks=[],yticks=[])
    ax.set_xlabel('Sector '+str(r['sector']),fontsize=10)
    ax.set_title('Where light vanished',fontsize=12,color=INK)


def tess(ax,d,curves,b,tic):
    # Discovery in one aperture, later observations in the wider field.
    # Stack visits only within sector and show pointwise medians.
    for sec,mode,color,marker,label in [(111 if tic==MONO else 110,0,TEAL,'o','Primary'),
                     (110,1,ORANGE,'s','Secondary')]:
        if mode and tic==REPEAT:continue
        t,y=curves[sec]
        tx,ys=[],[]
        for r in d[(d.sector==sec)&(d.secondary==mode)&d.used].itertuples():
            u=(t-r.trial)/r.window
            use=abs(u)<1
            tx.extend((t[use]-r.center)*24)
            ys.extend((y-r.baseline-u*r.slope-u*u*r.quad)[use])
        scale=10 if tic==MONO else 5
        xx=np.linspace(-scale,scale,51)
        x=np.asarray(tx)
        v=np.asarray(ys)
        center=.5*(xx[1:]+xx[:-1])
        vals=[np.median(v[(x>=l)&(x<h)]) if ((x>=l)&(x<h)).any() else np.nan for l,h in zip(xx,xx[1:])]
        ax.plot(center,vals,marker=marker,lw=1.3,color=color,ms=3.4,label=label)
    if tic==MONO:ax.legend(loc='lower left',fontsize=8,frameon=False)
    ax.set_xlim(-scale,scale)
    ax.axhline(0,color=INK,alpha=.45,lw=.8)
    ax.set(title='TESS eclipse profiles',ylabel='Flux change (electrons / s)',xlabel='Hours from each eclipse center')


def ir_panel(ax,d,b,tic):
    a=wise(False,*POS[tic],str(tic),3.,firstonly=True)
    scale=d[d.used&(d.secondary==0)].width.median()
    a['phase']=((a.t-b[0])/b[1]+.5)%1-.5
    a['template']=profile(a.phase.to_numpy(),0,scale/b[1])
    r=fit(a,scale/b[1],'w1',seed=7294,trials=20000,power=2.45)
    hrs=a.phase*24*b[1]
    show=13 if tic==MONO else 6.
    # W1 minus the visit baseline fitted jointly with the eclipse coefficient.
    ax.errorbar(hrs,a.w1_delta,yerr=a.w1sigmpro,fmt='o',ms=4.5,color=ORANGE,
                lw=.8,ecolor='#d4b5a0',alpha=.85)
    xx=np.linspace(-show,show,400)
    ax.plot(xx,r['depth_mag']*profile(xx,0,scale*24),lw=1.8,color=INK)
    ax.invert_yaxis()
    ax.set_xlim(-show,show)
    ax.set(title='NEOWISE at the predicted times',xlabel='Hours from primary eclipse',
           ylabel='Fading at 3.4 μm (mag)')


def draw(data):
    fig,axes=plt.subplots(2,3,figsize=(13.8,9.7),dpi=145,
                 gridspec_kw={'width_ratios':[.82,1.13,1.18]})
    fig.subplots_adjust(left=.055,bottom=.139,right=.975,top=.764,hspace=1.01,wspace=.36)
    fig.text(.047,.928,'Two neighboring stars explain apparent white dwarf dips',fontsize=21,
             color=INK,weight='bold')
    fig.text(.047,.879,'Infrared observations made years earlier also dim at the times predicted from visible light.',
             color=INK,fontsize=13)
    for i,tic in enumerate([MONO,REPEAT]):
        d,curves,b,cov,z=data[tic]
        name='TIC 44691315   •   29.59047 days between deep eclipses' if not i else 'TIC 22868360   •   2.457776 days between deep eclipses'
        fig.text(.048,.825 if i==0 else .403,name,color=TEAL,fontsize=14,weight='bold')
        panel(axes[i,0],z[(111 if not i else 110,0)])
        tess(axes[i,1],d,curves,b,tic)
        ir_panel(axes[i,2],d,b,tic)
        for ax in axes[i,1:]:
            ax.spines[['right','top']].set_visible(False)
            ax.title.set_color(INK)
    fig.text(.048,.058,'In the TESS difference images, cyan circles mark the white dwarfs. Dark squares mark the likely sources and crosses mark the measured centers.',
             fontsize=10.1,color=INK)
    fig.text(.048,.032,'The top middle panel aligns the two eclipses separately. They occur 4.16 days apart. Infrared curves use the TESS timing and width.',
             fontsize=10.1,color=INK)
    fig.savefig(RESULT/'two_clocks.png')
    plt.close(fig)


if __name__=='__main__':draw(prepare_results())
