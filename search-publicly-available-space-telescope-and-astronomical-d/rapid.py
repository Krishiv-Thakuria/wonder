"""Short-period follow-up. Fix one frequency on the first sector for each TIC.
Test it on the last sector with a random phase null preserving sub-day variability.
"""
import argparse
import json
import time
import numpy as np
import pandas as pd
from scipy.ndimage import median_filter
from scipy.optimize import minimize_scalar
from astropy.timeseries import LombScargle
from scan import read,sample,mad,C,O,dump

LOW,HIGH=12,330       # cycles / day
SPECTRA=O/'rapid'
SPECTRA.mkdir(exist_ok=True)
AMP_CUT=7.
N_SIM=100000
BLOCK=.25


def prepare_rapid(path):
    m,t,c,ok,f,e=read(path)
    if ok.sum()<1000:return m,None
    t=t[ok]
    # Background trends below several cycles per day are not of interest.
    # Apply the same filter and clipping to both flux streams.
    a=f[:,ok]
    y=a-median_filter(a,size=(1,121),mode='nearest')
    scale=np.maximum(mad(y),np.median(e[:,ok],axis=1))
    y=np.clip(y/scale[:,None],-5,5)*scale[:,None]
    return m,(t,y,e[:,ok],np.median(a,axis=1))


def peak(data):
    t,y,err,base=data
    # Use only the raw-aperture stream for selecting the peak.
    dt=t-t[0]
    ls=LombScargle(dt,y[0],err[0],normalization='psd')
    f,p=ls.autopower(method='fast',minimum_frequency=LOW,maximum_frequency=HIGH,
                     samples_per_peak=6)
    best=np.argmax(p)
    df=1/np.ptp(t)
    opt=minimize_scalar(lambda u:-ls.power(u,method='cython'),
                     bounds=(f[best]-.4*df,f[best]+.4*df),method='bounded',
                     options={'xatol':1e-9})
    freq=opt.x
    noise=np.median(p[(abs(f-freq)<10)&(abs(f-freq)>5*df)])/np.log(2)
    z=np.sqrt(-opt.fun/noise)
    amp1,amp2=[amplitude(t,y0,e0,freq) for y0,e0 in zip(y,err)]
    return dict(freq=freq,seconds=86400/freq,ampz=z,sap_amp=amp1,pdc_amp=amp2,
                sap_frac=amp1/base[0],pdc_frac=amp2/base[1],span=np.ptp(t))


def amplitude(t,y,err,freq):
    a=2*np.pi*freq*(t-t[0])
    X=np.column_stack([np.ones(len(y)),np.cos(a),np.sin(a)])
    fit=np.linalg.lstsq(X/err[:,None],y/err,rcond=None)[0]
    return np.linalg.norm(fit[1:])


def evaluate(path):
    m,data=prepare_rapid(path)
    ans={k:m[k] for k in ('tic','sector','crowd')}
    if data is not None: ans.update(peak(data))
    return ans


def confirm(path,freq,tic,block=BLOCK):
    m,data=prepare_rapid(path)
    t,y,e,b=data
    # Descriptive amplitude and phase consistency of the last sector at the
    # discovery frequency. No frequency refinement is allowed here.
    signal=y[0]
    dt=t-t[0]
    weight=1/e[0]**2
    phasor=(signal-np.average(signal,weights=weight))*np.exp(2j*np.pi*freq*dt)*weight
    idx=(dt/block).astype(int)
    pieces=np.bincount(idx,weights=phasor.real)+1j*np.bincount(idx,weights=phasor.imag)
    pieces=pieces[np.abs(pieces)>0]
    obs=abs(pieces.sum())
    rng=np.random.default_rng([20261230,int(tic),int(block*1440)])
    exceed=0
    # Rotate each block's complex amplitude independently. The null assumes
    # random relative phase across blocks. No assumption of white noise.
    for i in range(0,N_SIM,2000):
        ang=rng.random((2000,len(pieces)))*2*np.pi
        sim=np.exp(1j*ang)@pieces
        exceed+=int((abs(sim)>=obs).sum())
    return dict(blocks=len(pieces),lock=obs/abs(pieces).sum(),
                p=(1+exceed)/(1+N_SIM),fixed_amp=amplitude(t,signal,e[0],freq),
                fixed_pdc=amplitude(t,y[1],e[1],freq))


def report(data,do_test=False):
    records=[]
    for obs in data.itertuples():
        p=SPECTRA/(obs.product+'.json')
        if p.exists():
            records.append(json.loads(p.read_text()))
    d=pd.DataFrame(records).sort_values(['tic','sector'])
    d.to_csv(O/'rapid.csv',index=False)
    pairs=data.groupby('tic').sector.agg(['min','max']).query('min<max')
    m=len(pairs)
    print(len(d),'searched;',m,'planned first/last pairs')
    results=[]
    for tic,part in d.groupby('tic'):
        if tic not in pairs.index: continue
        first,last=pairs.loc[tic]
        if part.sector.min()!=first or part.sector.max()!=last:continue
        a,b=part.iloc[0],part.iloc[-1]
        if not (a.ampz>=AMP_CUT and np.isfinite(b.freq)):continue
        row=dict(tic=tic,s1=first,s2=last,seconds=a.seconds,ampz=a.ampz,last_z=b.ampz,
                 crowd1=a.crowd,crowd2=b.crowd,first_amp=a.sap_amp,freq=a.freq,
                 last_peak=b.freq,offset_res=abs(b.freq-a.freq)*b.span)
        if do_test:
            name=data[(data.tic==tic)&(data.sector==last)]['product'].iloc[0]
            for hours in (6,12):
                null=confirm(C/'lc'/name,a.freq,tic,hours/24)
                row.update({f"{k}{hours}":v for k,v in null.items()})
            row['p_adjusted']=min(1,max(row['p6'],row['p12'])*m)
        results.append(row)
    if results:
        frame=pd.DataFrame(results).sort_values('ampz',ascending=False)
        frame.to_csv(O/('confirmed.csv' if do_test else 'discovery.csv'),index=False)
        print(frame.round(5).head(10).to_string(index=False))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--watch',action='store_true')
    ap.add_argument('--summarize',action='store_true')
    ap.add_argument('--test',action='store_true')
    args=ap.parse_args()
    data=sample()
    if not args.summarize:
        start=time.time()
        for i,name in enumerate(data['product']):
            path=C/'lc'/name
            out=SPECTRA/(name+'.json')
            if out.exists():continue
            while args.watch and not path.exists(): time.sleep(8)
            if path.exists():
                dump(evaluate(path),out)
                if (i+1)%100==0 or i<2:print(i+1,round(time.time()-start,1),flush=True)
    report(data,args.test)
