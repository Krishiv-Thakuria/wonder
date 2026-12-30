"""Search the stellar timing residuals for an additional periodic delay.
Test all frequencies in every null draw, including the seasonal aliases.
"""
import argparse
import numpy as np
import pandas as pd
from spin import daily,T0,TICS,SECTORS,P0,SPDAY
from products import filenames
from download import lightcurve
from controls import plt,INK,TEAL,ORANGE,RESULT
from common import O

PERIODS=[4,7,14,30,60,100,180,365.25,500,730.5,1000]
DELAYS=[0.,.5,1.,1.5,2.,2.5,3.,4.,5.,7.,10.,15.]
DRAWS=100000


def observations():
    visits=[]
    for s in SECTORS:
        p=lightcurve(filenames(s)[TICS[0]])
        d=daily(p,0)
        d['sector']=s
        z=(d.c+1j*d.s).to_numpy()
        d['delay']=P0*(np.angle(z)/(2*np.pi)-.31)
        d['scale']=d.delay.std()
        visits.append(d)
    return pd.concat(visits,ignore_index=True)


def matrices(t,weight,freq):
    # Work in whitened coordinates. Orthogonalize each sinusoid pair after
    # removing a timing intercept and slope (the freely adjusted spin clock).
    x=np.column_stack([np.ones(len(t)),t])*weight[:,None]
    q=np.linalg.qr(x,mode='reduced')[0]
    phi=2*np.pi*np.outer(freq,t)
    h=np.stack([np.cos(phi),np.sin(phi)],axis=-1)*weight[None,:,None]
    h=h-q@(q.T@h)
    basis=np.linalg.qr(h,mode='reduced')[0]
    return q,np.ascontiguousarray(basis.transpose(0,2,1).reshape(-1,len(t)))


def scan_signs(rng,resid,block,basis,draws):
    _,idx=np.unique(block,return_inverse=True)
    # Precompute the contribution of each whole block to every test.
    design=np.eye(idx.max()+1)[idx]*resid[:,None]
    proj=(basis@design).T.copy()
    maxima=[]
    for k in range(0,draws,256):
        signs=rng.choice([-1.,1.],(min(256,draws-k),len(proj)))
        yz=(signs@proj).reshape(len(signs),-1,2)
        maxima.extend(np.max(yz[:,:,0]**2+yz[:,:,1]**2,axis=1))
    return np.array(maxima)


def sensitivity(rng,resid,block,t,w,threshold,freq,basis):
    """At the exact injected frequency, does the fit pass the global cutoff?
    Separately count recoveries in the actual scan with period identification.
    Null data retain the observed residuals.
    """
    _,idx=np.unique(block,return_inverse=True)
    n=10000
    output=[]
    for period in PERIODS:
        _,proj=matrices(t,w,np.array([1/period]))
        coefs=proj@(np.eye(idx.max()+1)[idx]*resid[:,None])
        signs=rng.choice([-1.,1.],(n,len(coefs[0])))
        base=signs@coefs.T
        phase=rng.uniform(0,2*np.pi,n)
        sinusoid=np.sin((2*np.pi/period)*t[None,:]+phase[:,None])
        pattern=sinusoid@(proj*w).T
        for amp in DELAYS:
            frac=np.mean(np.sum((base+amp*pattern)**2,axis=1)>threshold)
            found=0
            total=0
            for start in range(0,n,125):
                cut=slice(start,start+125)
                obs=signs[cut][:,idx]*resid[None,:]+amp*sinusoid[cut]*w
                v=(obs@basis.T).reshape(len(obs),-1,2)
                stat=v[:,:,0]**2+v[:,:,1]**2
                peak=stat.argmax(axis=1)
                strong=stat.max(axis=1)>threshold
                total+=int(strong.sum())
                found+=int((strong&(abs(freq[peak]-1/period)<1/np.ptp(t))).sum())
            output.append(dict(period_days=period,delay_s=amp,pass_fraction=frac,
                               detected=total/n,identified=found/n))
        print('completed',period,'days',flush=True)
    return pd.DataFrame(output)


def run(draws=DRAWS):
    rng=np.random.default_rng(238615)
    d=observations()
    t=d.t.values-T0
    w=1/d.scale.values
    freq=np.arange(1/1000,1/3,1/(6*np.ptp(t)))
    q,H=matrices(t,w,freq)
    y=d.delay.to_numpy()*w
    resid=y-q@(q.T@y)
    d['residual_s']=resid/w
    d.to_csv(RESULT/'daily.csv',index=False,float_format='%.10g')
    score=((H@y).reshape(-1,2)**2).sum(axis=1)
    best=score.argmax()
    bestp=1/freq[best]
    fit=np.column_stack([np.ones(len(t)),t,np.sin(2*np.pi*t/bestp),np.cos(2*np.pi*t/bestp)])
    amp=np.linalg.norm(np.linalg.lstsq(fit*w[:,None],y,rcond=None)[0][2:])
    print(len(t),'days',len(freq),'frequencies',bestp,score[best],amp,flush=True)
    rows=[]
    for length in [1,3,7]:
        block=np.floor(d.t.values/length)
        null=scan_signs(rng,resid,block,H,draws)
        p=(1+np.sum(null>=score[best]))/(1+draws)
        row=dict(days=length,blocks=len(np.unique(block)),draws=draws,period=bestp,
                 amp=amp,score=score[best],cut99=np.quantile(null,.99),global_p=p)
        print(row,flush=True)
        rows.append(row)
    tests=pd.DataFrame(rows)
    cut=tests.cut99.max()
    print("Conservative cutoff across three block lengths",cut,flush=True)
    sens=sensitivity(rng,resid,np.floor(d.t.values/3),t,w,cut,freq,H)
    print(sens.pivot(index='period_days',columns='delay_s',values='pass_fraction').round(2))
    if draws==DRAWS:
        tests.to_csv(RESULT/'timing.csv',index=False,float_format='%.10g')
        sens.to_csv(RESULT/'timing_response.csv',index=False,float_format='%.6g')
        np.savez(O/'timing.npz',freq=freq,score=score)
    return tests,sens


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--draws',type=int,default=DRAWS)
    args=ap.parse_args()
    run(args.draws)
