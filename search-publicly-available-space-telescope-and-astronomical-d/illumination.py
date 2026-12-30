"""Measure relative orbital light of WD 0137-349 in separate TESS visits."""
import numpy as np
import pandas as pd
from scipy.stats import chi2
from products import filenames
from download import lightcurve
from scan import read,mad
from controls import plt,INK,TEAL,ORANGE,RESULT

TIC=32307067
PERIOD=.07943002  # Casewell et al. (2015), Table 2, in days
TREF=4200.         # Arbitrary reference, not an inferior conjunction
REPS=10000
SECTORS=[3,30,104,105,106,107]


def design(t):
    ang=2*np.pi*(t-TREF)/PERIOD
    return np.column_stack([np.cos(ang),np.sin(ang),np.cos(2*ang),np.sin(2*ang)])


def analyze_orbit(sec,stream=0,duration=1.):
    name=filenames(sec)[TIC]
    m,t,c,ok,f,e=read(lightcurve(name))
    t=t[ok]
    f=f[stream,ok]
    e=e[stream,ok]
    mid=np.median(f)
    # Use SAP with the pipeline's constant contamination estimate. PDCSAP
    # already includes this correction. Units are fractions of system light.
    norm=mid*(m['crowd'] if stream==0 else 1.)
    y=(f-mid)/norm
    err=e/norm
    x=design(t)
    groups=np.floor((t-t.min())/duration)
    xtx=[]; xty=[]; series=[]
    # Profile out an independent weighted straight line for each time block
    # from the model and the data, so the filter is in the forward model.
    for g in np.unique(groups):
        mask=groups==g
        if mask.sum()<100: continue
        tg=t[mask];yg=y[mask];eg=err[mask];xg=x[mask]
        trend=np.column_stack([np.ones(len(tg)),tg-tg.mean()])
        use=np.ones(len(tg),bool)
        for step in range(2):
            w=use[:,None]/eg[:,None]
            a=np.column_stack([xg,yg])
            z=a-trend@np.linalg.lstsq(w*trend,w*a,rcond=None)[0]
            X=z[:,:4];Y=z[:,4]
            coef=np.linalg.lstsq(w*X,w[:,0]*Y,rcond=None)[0]
            resid=(Y-X@coef)/eg
            if step==0:
                use=abs(resid)<6*max(1,mad(resid))
        if use.sum()<100: continue
        xtx.append((X*w).T@(X*w))
        xty.append((X*w).T@(Y*w[:,0]))
        flat=yg-trend@np.linalg.lstsq(trend*w,(yg-xg@coef)*w[:,0],rcond=None)[0]
        series.append(np.column_stack([tg[use],flat[use]]))
    xtx=np.array(xtx);xty=np.array(xty)
    fit=np.linalg.solve(xtx.sum(axis=0),xty.sum(axis=0))
    rng=np.random.default_rng([20261230,sec,int(24*duration)])
    count=rng.multinomial(len(xtx),np.ones(len(xtx))/len(xtx),size=REPS)
    A=np.einsum('ij,jkl->ikl',count,xtx)
    boot=np.linalg.solve(A,(count@xty)[:,:,None])[:,:,0]
    amp=np.linalg.norm(fit[:2])
    phase=np.arctan2(fit[1],fit[0])/(2*np.pi)
    boot_amp=np.linalg.norm(boot[:,:2],axis=1)
    boot_phase=np.arctan2(boot[:,1],boot[:,0])/(2*np.pi)
    delta=(boot_phase-phase+.5)%1-.5
    stats=dict(sector=sec,stream=['SAP','PDCSAP'][stream],block_hours=24*duration,
        points=sum(map(len,series)),blocks=len(xtx),crowd=m['crowd'],mean_time=t.mean(),
        amplitude_pct=amp*100,error_pct=boot_amp.std()*100,phase=phase,phase_err=delta.std(),
        harmonic_pct=100*np.linalg.norm(fit[2:]),cos2_pct=100*fit[2],sin2_pct=100*fit[3],
        cos2_err=100*boot[:,2].std(),sin2_err=100*boot[:,3].std())
    return stats,fit,np.concatenate(series),100*boot_amp


def summarize(d):
    w=d.error_pct.values**-2
    avg=np.average(d.amplitude_pct,weights=w)
    q=np.sum(w*(d.amplitude_pct-avg)**2)
    print('constant amplitude',avg,'Q',q,'dof',len(d)-1,'conditional p',chi2.sf(q,len(d)-1))


def phase_fit(d):
    # A local photometric period, on the cycle-count branch nearest the
    # published orbit. No attempt to assign a physical hotspot longitude.
    x=d.mean_time.to_numpy()-TREF
    y=d.phase.to_numpy()
    e=d.phase_err.to_numpy()
    A=np.column_stack([np.ones(len(x)),x])/e[:,None]
    pars=np.linalg.lstsq(A,y/e,rcond=None)[0]
    cov=np.linalg.inv(A.T@A)
    offset,drift=pars
    period=1/(1/PERIOD-drift)
    scatter=np.sum((y/e-A@pars)**2)
    se=np.sqrt(cov[1,1])*period**2*np.sqrt(max(1,scatter/(len(y)-2)))
    print('period, uncertainty (days), Q, dof',period,se,scatter,len(y)-2)
    return period,se,scatter


def main():
    rows=[];series={};fits={};trials={}
    for sec in SECTORS:
        for j,duration in [(0,1.),(1,1.),(0,.5)]:
            row,coef,s,boot=analyze_orbit(sec,j,duration)
            rows.append(row)
            if j==0 and duration==1.:
                series[sec]=s
                fits[sec]=coef
                trials[sec]=boot
    df=pd.DataFrame(rows)
    df.to_csv(RESULT/'illumination.csv',index=False,float_format='%.9g')
    pick=df[(df.stream=='SAP')&(df.block_hours==24)]
    print(pick.round(6).to_string(index=False))
    for key,d in df.groupby(['stream','block_hours']):
        print(key)
        summarize(d)
        phase_fit(d)
    recent=pick[pick.sector>=104]
    summarize(recent)
    wt=recent.error_pct.values**-2
    avg=np.average(recent.amplitude_pct,weights=wt)
    print('recent weighted mean (%)',avg,'SE',1/np.sqrt(wt.sum()))
    early=pick[pick.sector<104]
    bootdiff=(np.average([trials[k] for k in recent.sector],axis=0,weights=wt)
              -np.average([trials[k] for k in early.sector],axis=0,weights=early.error_pct.values**-2))
    print('recent - early amplitude (percentage points)',np.percentile(bootdiff,[2.5,50,97.5]))
    fig,ax=plt.subplots(1,2,figsize=(11.7,5.4),dpi=150,gridspec_kw={'width_ratios':[1.55,1]})
    fig.subplots_adjust(left=.086,right=.966,top=.735,bottom=.215,wspace=.30)
    fig.text(.05,.90,'A brown dwarf shows its heated face',weight='bold',fontsize=21,color=INK)
    fig.text(.05,.824,'WD 0137−349 changes brightness every 114 minutes. Its orbit provides a natural explanation.',fontsize=12,color=INK)
    ref=np.angle(np.mean(np.exp(2j*np.pi*recent.phase)))/(2*np.pi)
    grid=np.linspace(-.5,.5,301)
    for sec in SECTORS:
        color=TEAL if sec>=104 else ORANGE
        x,y=series[sec].T
        phase=((x-TREF)/PERIOD-ref+.5)%1-.5
        edges=np.linspace(-.5,.5,32)
        means=np.array([y[(phase>=a)&(phase<b)].mean() for a,b in zip(edges[:-1],edges[1:])])
        ax[0].scatter((edges[:-1]+edges[1:])/2,means*100,s=10,alpha=.54,color=color)
        ax[0].plot(grid,design(TREF+(grid+ref)*PERIOD)@fits[sec]*100,lw=1.3,color=color,alpha=.9)
    ax[0].set_xlim(-.5,.5)
    ax[0].set_xlabel('Phase from recent fundamental maximum')
    ax[0].set_ylabel('System light change (%)')
    for i,r in enumerate(pick.itertuples()):
        color=TEAL if r.sector>=104 else ORANGE
        ax[1].errorbar(i,r.amplitude_pct,yerr=1.96*r.error_pct,fmt='o',ms=6,color=color,capsize=4)
    ax[1].set_xticks(range(len(pick)),labels=pick.sector)
    ax[1].set_xlabel('TESS sector')
    ax[1].set_ylabel('Orbital semi-amplitude (%)')
    ax[1].axhline(avg,ls='--',lw=1,color=TEAL)
    for a in ax:
        a.spines[['right','top','left']].set_visible(False)
        a.grid(axis='y',alpha=.2)
        a.tick_params(colors=INK)
    fig.text(.05,.057,'Orange = archival visits. Green = 2026. Bars show ±1.96 daily bootstrap errors. Flux includes both objects.',fontsize=10,color=INK)
    fig.savefig(RESULT/'illumination.png')
    plt.close(fig)


if __name__=='__main__':main()
