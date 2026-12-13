"""Known-process negative controls, no recorded locations required.

All paths except the periodic positive control have no explicit clock.
None uses attention to a list of previously visited locations.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.signal import lfilter
from design import features
from tracks import HOUR,RADIUS,Track,clip
from predictors import predict,local,kernel
from evaluate import summarize

CASES=['brownian','brownian_noise','persistent','persistent_noise','jitter_only',
       'OU2','OU8','OU32','OU128','OU32_noise','inertial_OU','box','box_persistent',
       'rough','smooth','daily_center']

def path(name,n,rng):
    # Innovations have 100 m per-axis SD. Burn in all bounded processes.
    size=n+1500
    def noise():
        return rng.normal(size=size)+1j*rng.normal(size=size)
    eps=100*noise()
    if name=='jitter_only':
        return 25*noise()[-n:]
    elif name.startswith('OU'):
        tau=float(name.split('_')[0][2:])
        x=lfilter([1],[1,-np.exp(-1/tau)],eps)
    elif name=='inertial_OU':
        x=lfilter([1],[1,-1.55,.58],eps)
    elif name=='daily_center':
        phase=rng.uniform(0,2*np.pi)
        x=600*np.exp(1j*(phase+np.arange(size)*2*np.pi/24))+eps
    elif name in ('rough','smooth'):
        # Fractional Gaussian noise via circulant embedding with H=.3 or .7.
        H=.3 if name=='rough' else .7
        j=np.arange(n)
        r=.5*(abs(j-1)**(2*H)-2*j**(2*H)+(j+1)**(2*H))
        cov=np.r_[r,0.,r[:0:-1]]
        power=np.fft.fft(cov).real
        assert power.min()>-1e-6
        z=rng.normal(size=2*n)+1j*rng.normal(size=2*n)
        inc=np.fft.ifft(np.sqrt(power.clip(0))*np.fft.fft(z))[:n]
        return 100*inc.cumsum()
    else:
        if 'persistent' in name:
            eps=lfilter([np.sqrt(1-.7**2)],[1,-.7],eps)
        x=eps.cumsum()
        if name.startswith('box'):
            def reflect(v):
                return abs((v+500)%2000-1000)-500
            x=reflect(x.real)+1j*reflect(x.imag)
    if name.endswith('_noise'):
        x+=100*noise()
    return x[-n:]

def simulate(case,seed,n,model,gap):
    rng=np.random.default_rng(seed)
    z=path(case,n,rng)
    tr=Track(dict(id=case,cluster=case,species='sim',group='sim'),int(seed),
             np.arange(n)*HOUR,np.column_stack([z.real,z.imag])/RADIUS)
    d=features(tr,gap=gap,hmm=True,extra=not gap)
    p=predict(d,model,clock=not gap,gap=gap)
    out=summarize(d,p,'gap' if gap else 'main')
    # What would an analyst see if re-fitting a conditional model to this null?
    X=np.column_stack([*local(d).values(),(1-d.crw.values)**2*kernel(d)])
    return out, (X.conj().T@X).real/len(d), (X.conj().T@d.y.values).real/len(d)

def run(case,reps,n,gap):
    model=json.loads(Path('coefficients.json').read_text())
    start=40000+CASES.index(case)*10000
    rows,G,b=zip(*(simulate(case,start+seed,n,model,gap) for seed in range(reps)))
    df=pd.DataFrame(rows)
    result=dict(case=case,scenario='gap' if gap else 'main',reps=reps,locations=n)
    for a,ref in [('field','local'),('stack','strong'),('field','hmm'),('diel','field')]:
        if a not in df:
            continue
        gain=df[ref]-df[a]
        key=a+'_vs_'+ref
        result[key]=gain.mean()
        result[key+'_se']=gain.std(ddof=1)/np.sqrt(reps)
    # Fit on independent first half of the synthetic tracks. score without
    # clipping via quadratic sufficient statistics on the second half.
    split=reps//2
    losses=[]
    for k in (6,7):
        x=np.mean(G[:split],axis=0)[:k,:k]
        y=np.mean(b[:split],axis=0)[:k]
        beta=np.linalg.solve(x+.0001*np.eye(k),y)
        losses.append(np.array([1-2*v[:k]@beta+beta@a[:k,:k]@beta for a,v in zip(G[split:],b[split:])]))
    gain=losses[0]-losses[1]
    result.update(refit_coefficient=beta[-1],refit_gain=gain.mean(),refit_se=gain.std(ddof=1)/np.sqrt(len(gain)))
    print(case,result['scenario'],round(result['field_vs_local'],6),round(result['stack_vs_strong'],6),
          round(result['refit_gain'],6),flush=True)
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--reps',type=int,default=100)
    p.add_argument('--length',type=int,default=3000)
    p.add_argument('--output',default='results/nulls.csv')
    ns=p.parse_args()
    Path(ns.output).parent.mkdir(parents=True,exist_ok=True)
    out=[]
    for gap in (0,1):
        for case in CASES:
            out.append(run(case,ns.reps,ns.length,gap))
            pd.DataFrame(out).to_csv(ns.output,index=False,float_format='%.10g')
