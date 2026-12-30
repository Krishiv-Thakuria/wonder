"""Evaluate aliasing, cadence dependence and timing sensitivity."""
from scipy.signal import find_peaks
from spin import main, TICS, SECTORS, daily, sectorfit, clockfit, P0, T0, SPDAY
from controls import np,pd,plt,RESULT,INK,TEAL,ORANGE
from download import lightcurve
from products import filenames

FAST=[39,66,67,93,94]


def alias_grid(d):
    dt=(d.t.to_numpy()-T0)*SPDAY
    z=(d.c+1j*d.s).to_numpy()
    z=z/np.abs(z)
    p=P0+np.linspace(-.04,.04,40001)
    coh=[]
    for piece in np.array_split(p,100):
        drift=(1/P0-1/piece)
        coh.extend(abs(np.exp(-2j*np.pi*np.outer(drift,dt))@z)/len(z))
    c=np.asarray(coh)
    peaks=find_peaks(c)[0]
    peaks=peaks[np.argsort(-c[peaks])]
    print('Local alias test',pd.DataFrame(dict(period=p[peaks[:4]],coherence=c[peaks[:4]])))
    return p,c


def report():
    df=main()
    fast=[]
    blocks=[]
    for s in SECTORS:
        name=filenames(s)[TICS[0]]
        blocks.append(daily(lightcurve(name),0))
        if s in FAST:
            fn=name.replace('-s_lc','-a_fast-lc')
            fast.append(dict(tic=TICS[0],sector=s,stream='20 sec SAP',
                        product=fn,**sectorfit(lightcurve(fn),0)))
    df=pd.concat([df,pd.DataFrame(fast)],ignore_index=True)
    df.to_csv(RESULT/'spin.csv',index=False,float_format='%.11g')
    p,c=alias_grid(pd.concat(blocks))
    tab=[]
    for (tic,stream),d in df.groupby(['tic','stream']):
        beta,oc,q,period,se,cov=clockfit(d)
        beta2,oc2,q2,p2,se2,cov2=clockfit(d,2)
        scale=2*(p2/(1000*SPDAY))**2
        tab.append(dict(tic=tic,stream=stream,N=len(d),period_s=period,se_s=se,
                        chi2=q,chi2_quad=q2,pdot=scale*beta2[2],pdot_err=scale*np.sqrt(cov2[2,2])))
    table=pd.DataFrame(tab)
    print(table.to_string(index=False))
    table.to_csv(RESULT/'spin_fit.csv',index=False,float_format='%.12g')
    a=df[(df.tic==TICS[0])&(df.stream=='SAP')]
    b=df[df.stream=='20 sec SAP']
    beta,oc,q,period,se,cov=clockfit(a)
    fast_oc=(b.phase-beta[0]-beta[1]*(b.t-T0)/1000)*P0
    print('20s residuals in s',fast_oc.round(3).to_list())
    leave=[clockfit(a[a.sector!=s])[3] for s in SECTORS]
    print('leave out one sector',min(leave),max(leave))
    fig,ax=plt.subplots(1,2,figsize=(11.7,5.4),dpi=150,gridspec_kw={'width_ratios':[1,1.45]})
    fig.subplots_adjust(left=.082,right=.961,top=.715,bottom=.23,wspace=.27)
    fig.text(.045,.91,'One rotation signal in two apertures',weight='bold',color=INK,fontsize=21)
    fig.text(.045,.832,'The known magnetic white dwarf RE J0317−853 keeps the same beat across six years of TESS observations.',fontsize=11.7,color=INK)
    ax[0].plot((p-P0)*1000,c,color=TEAL,lw=1.4)
    ax[0].set_xlabel('Period offset from 725.7277 s (ms)')
    ax[0].set_ylabel('Phase coherence')
    ax[0].set_title('Test of alternative periods',loc='left',weight='bold',color=INK,fontsize=12)
    ax[0].set_ylim(-.02,1.06);ax[0].set_xlim(-40,40)
    ax[1].axhline(0,color=INK,ls='--',lw=1)
    for j,(tic,txt,col,marker) in enumerate([(TICS[0],'Magnetic star',TEAL,'o'),(TICS[1],'Neighbor',ORANGE,'s')]):
        part=df[(df.tic==tic)&(df.stream=='SAP')]
        y=(part.phase-beta[0]-beta[1]*(part.t-T0)/1000)*P0
        ax[1].errorbar(np.arange(8)+.18*(j-.5),y,yerr=part.err*P0,marker=marker,label=txt,
                       color=col,ls='none',ms=5,capsize=3,lw=1.2)
    ax[1].set_xticks(np.arange(8),labels=SECTORS)
    ax[1].set_ylim(-2.9,4.3)
    ax[1].set_xlabel('TESS sector')
    ax[1].set_ylabel('Timing residual (s)')
    ax[1].set_title('Offsets from a steady rotation',loc='left',weight='bold',color=INK,fontsize=12)
    ax[1].legend(frameon=False,ncol=2,fontsize=9,loc='upper left')
    for a in ax:
        a.spines[['top','right','left']].set_visible(False)
        a.tick_params(colors=INK)
        a.grid(axis='y',alpha=.22)
    fig.text(.045,.056,'Two-minute photometry  •  Bars show one formal standard error. The apertures share light and cannot count as separate detections.',color=INK,fontsize=10)
    fig.savefig(RESULT/'spin.png')
    plt.close(fig)


if __name__=='__main__':report()
