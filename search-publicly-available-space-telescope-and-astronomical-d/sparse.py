"""Audit sparse periodic alignments in individual sectors and other visits."""
import numpy as np
import pandas as pd
from astropy.io import fits
from common import O,C
from products import filenames
from download import lightcurve,sample
from controls import plt,RESULT,TEAL,INK,ORANGE
from sparse_null import CASES,phot
from longperiod import best,offsets
from scan import read,mad

OTHER={1992708931:[92],1398362320:[39],401283890:[10,11,37,64],766185507:[90,93,94,95,96,98]}


def earlier():
    for tic,sectors in OTHER.items():
        for s in sectors:
            print(tic,s,lightcurve(filenames(s)[tic]),flush=True)


def track(tic,s):
    x=phot(tic,s)
    r=best(x)[0]
    base=r['base']
    m=2
    while m*base<len(x):m*=2
    j=r['phase_bin']
    k=r['minutes']//4
    idx=np.arange(m)[:,None]*base+((j+offsets(m,r['drift'])[:,None]+np.arange(k)[None,:])%base)
    idx=np.sort(idx[idx<len(x)])
    idx=idx[x[idx,1]>0]
    g=np.cumsum(np.r_[True,np.diff(idx)>2*k])-1
    events=[]
    file=lightcurve(filenames(s)[tic])
    meta,t,cad,ok,f,e=read(file)
    with fits.open(file) as h:
        d=h[1].data
        a=np.array([*f,d['SAP_BKG'],d['POS_CORR1'],d['POS_CORR2']],float)
    for q in np.unique(g):
        i=idx[g==q]
        on=np.isin((cad-cad[0])//2,i)&ok
        tc=np.mean(t[on])
        off=(abs(t-tc)*1440>r['minutes'])&(abs(t-tc)*1440<r['minutes']+35)&ok
        diff=np.nanmean(a[:,off],axis=1)-np.nanmean(a[:,on],axis=1)
        noise=mad(a[:,off])*np.sqrt(1/on.sum()+1/off.sum())
        y=diff/noise
        events.append(dict(tic=tic,sector=s,camera=meta['camera'],ccd=meta['ccd'],crowd=meta['crowd'],
                        btjd=tc,cad0=cad[on][0],cad1=cad[on][-1],samples=on.sum(),baseline=off.sum(),
                        score=x[i,0].sum()/np.sqrt(x[i,1].sum()),period=r['period'],minutes=r['minutes'],
                        loss=diff[0],target_flux=meta['crowd']*np.median(f[0,ok]),sap_z=y[0],pdc_z=y[1],
                        bkg_z=y[2],dx_z=y[3],dy_z=y[4]))
    return pd.DataFrame(events)


def events():
    return pd.concat([track(tic,s) for tic,s in CASES],ignore_index=True)




def controls(d):
    # Other stars in the same sector and camera at the very same
    # spacecraft cadence numbers. Do not require their clocks to be aligned.
    rows=[]
    for (s,cam),batch in d.groupby(['sector','camera']):
        obs=sample()
        part=obs[(obs.sector==s)&(obs.Camera==cam)&~obs.tic.isin(d.tic)]
        for row in part.itertuples():
            if not (C/'lc'/row.product).exists():
                raise RuntimeError('Run download.py for the same-camera controls')
            m,t,cad,ok,f,e=read(C/'lc'/row.product)
            if ok.sum()<500:continue
            for event in batch.itertuples():
                dt=2*(cad-(event.cad0+event.cad1)*.5)
                on=(cad>=event.cad0)&(cad<=event.cad1)&ok
                off=(abs(dt)>event.minutes)&(abs(dt)<event.minutes+35)&ok
                if on.sum()<2 or off.sum()<12:continue
                diff=f[:,off].mean(axis=1)-f[:,on].mean(axis=1)
                noise=np.maximum(mad(f[:,off]),np.median(e[:,off],axis=1))*np.sqrt(1/on.sum()+1/off.sum())
                rows.append(dict(cad0=event.cad0,camera=cam,sector=s,tic=row.tic,ccd=m['ccd'],
                    target=event.tic,other_ccd=m['ccd']!=event.ccd,sap=diff[0]/noise[0],pdc=diff[1]/noise[1]))
    frame=pd.DataFrame(rows)
    return frame


def fold_visit(path,p,duration):
    # At fixed discovery period allow *any* phase in the comparison sector
    # because the discovery period is not precise over years. Use the same
    # high-pass and clipping as the original search in both flux series.
    from scipy.ndimage import median_filter
    m,t,cad,ok,f,e=read(path)
    t=t[ok]
    flux,err=f[:,ok],e[:,ok]
    y=(median_filter(flux,(1,61),mode='nearest')-flux)/err
    y=np.clip(y/np.maximum(1,mad(y))[:,None],-5,5)
    u=(t-t[0])%p
    ix=np.argsort(u)
    phases=np.r_[u[ix],u[ix]+p]
    a=np.column_stack([y[:,ix],y[:,ix]])
    left=np.arange(len(ix))
    right=phases.searchsorted(phases[:len(ix)]+duration/1440-1.e-9)
    count=right-left
    c=np.c_[np.zeros(2),np.cumsum(a,axis=1)]
    z=(c[:,right]-c[:,left])/np.sqrt(count)
    z[:,count<max(6,.4*(np.ptp(t)/p)*(duration/2))]=-np.inf
    joint=np.min(z,axis=0)
    j=np.argmax(z[0])
    return dict(tic=m['tic'],sector=m['sector'],period=p,minutes=duration,crowd=m['crowd'],
             sap=z[0,j],pdc_at_sap=z[1,j],best_joint=joint.max(),samples=count[j])


def comparisons(d):
    rows=[]
    for tic,s in CASES:
        r=d[d.tic==tic].iloc[0]
        for sec in [s]+OTHER[tic]:
            rows.append(dict(discovery=sec==s,**fold_visit(lightcurve(filenames(sec)[tic]),r.period,r.minutes)))
    return pd.DataFrame(rows)


def audit():
    d=events()
    c=controls(d)
    ctr=c.groupby('cad0').agg(n=('tic','size'),ctrl_sap=('sap','median'),ctrl_pdc=('pdc','median'),
                    n_abs3=('sap',lambda x:(abs(x)>=3).sum()))
    d=d.merge(ctr,on='cad0',how='left')
    print(d[['tic','cad0','n','ctrl_sap','ctrl_pdc','n_abs3']].round(3).to_string(index=False))
    comp=comparisons(d)
    print(comp.round(3).to_string(index=False))
    return d,c,comp


def plot(d,comp):
    from sparse_null import report
    table=report()
    table.to_csv(RESULT/'sparse_null.csv',index=False)
    fig,axes=plt.subplots(2,2,figsize=(11.9,7.35),dpi=145)
    fig.subplots_adjust(top=.74,left=.087,bottom=.17,right=.97,wspace=.24,hspace=.6)
    fig.text(.048,.906,'Can unrelated dips line up by chance?',fontsize=23,weight='bold',color=INK)
    fig.text(.048,.84,'Each panel shows 2,000 searches after shuffling one-hour segments. The orange line marks the original peak.',fontsize=11.6,color=INK)
    for a,r in zip(axes.flat,table.itertuples()):
        trial=pd.read_csv(O/f'null-{r.tic}-{r.sector}.csv')
        a.hist(trial.score,bins=34,color=TEAL,alpha=.79)
        a.axvline(r.score,color=ORANGE,lw=2.4)
        a.spines[['right','top']].set_visible(False)
        a.set_title(f'TIC {r.tic}    •    {r.period:.2f} d',loc='left',color=INK,fontsize=12)
        a.text(1.,1.049,f'{r.exceed:,} of 2,000 as high',transform=a.transAxes,ha='right',color=ORANGE,fontsize=10)
        a.set_ylabel('Searches')
        a.set_xlabel('Strongest dimming score')
    fig.text(.049,.036,'The four fields were selected from 4,375 light curves. The counts above are local comparisons, before correction for selection.',fontsize=10.3,color=INK)
    fig.savefig(RESULT/'sparse.png')


if __name__=='__main__':
    earlier()
    d,c,v=audit()
    d.to_csv(RESULT/'sparse_dips.csv',index=False,float_format='%.11g')
    v.to_csv(RESULT/'sparse_visits.csv',index=False,float_format='%.11g')
    plot(d,v)
