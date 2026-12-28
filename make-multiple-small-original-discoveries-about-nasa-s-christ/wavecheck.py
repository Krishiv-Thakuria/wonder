"""How easily can stochastic red variability mimic V366 Mon's smooth wave?

All observed and simulated period scans use the same 25-day bin locations.
They are single-star sensitivity tests, not a formal discovery probability.
"""
import argparse
import numpy as np
import pandas as pd
from forecast import fit, training, SEQ, TRIALS
from seasons import sample, rank
from blink import write_csv


def basis(t,grid):
    # Two orthonormal columns per trial period, projected off a constant.
    arg=(t[None,:]-t.min())*2*np.pi/grid[:,None]
    design=np.stack([np.sin(arg),np.cos(arg)],axis=2)
    design-=design.mean(axis=1,keepdims=True)
    q,_=np.linalg.qr(design)
    return q.transpose(1,0,2).reshape(len(t),-1).copy()


def scan(curves,q,grid):
    s=curves-curves.mean(axis=1,keepdims=True)
    proj=(s@q).reshape(len(s),len(grid),2)
    power=np.sum(proj**2,axis=2)/np.sum(s**2,axis=1,keepdims=True)
    idx=power.argmax(axis=1)
    return power[np.arange(len(s)),idx],grid[idx]


def rednoise(t,y,band,trials):
    grid=TRIALS[::4]
    q=basis(t,grid)
    obs,per=scan(y[None,:],q,grid)
    out=[]
    for tau in [0,30,90,180,365,730,1460]:
        rng=np.random.default_rng([423,band,tau])
        values=[]
        # Stationary zero-mean Gaussian process with exponential autocovariance.
        # Variance cancels in this normalized periodogram. No extra white noise.
        eye=np.eye(len(t))
        cov=np.exp(-abs(t[:,None]-t[None,:])/tau) if tau else eye
        matrix=np.linalg.cholesky(cov)
        for i in range(0,trials,500):
            n=min(500,trials-i)
            x=rng.standard_normal((n,len(t)))@matrix.T
            values.append(scan(x,q,grid)[0])
        vals=np.concatenate(values)
        exceed=int((vals>=obs[0]-1e-10).sum())
        out.append(dict(band=band,days=tau,grid_step=4,period=per[0],power=obs[0],trials=trials,
                        exceed=exceed,tail=(exceed+1)/(trials+1),median=np.median(vals),
                        p95=np.quantile(vals,.95),p99=np.quantile(vals,.99)))
        print("noise",band,tau,exceed,trials,flush=True)
    return out


def bootstrap(t,y,model,period,band,trials):
    # Conditional uncertainty only, circular resampling of residual blocks in time order.
    q=basis(t,TRIALS)
    fitval=model.model(t,1/period)
    dev=y-fitval
    out=[]
    for width in [1,4,8,16]:
        rng=np.random.default_rng([1152,band,width])
        values=[]
        for j in range(0,trials,250):
            n=min(trials-j,250)
            starts=rng.integers(len(t),size=(n,int(np.ceil(len(t)/width))))
            idx=(starts[:,:,None]+np.arange(width))%len(t)
            synth=fitval+dev[idx.reshape(n,-1)[:,:len(t)]]
            values.append(scan(synth,q,TRIALS)[1])
        per=np.concatenate(values)
        out.append(dict(band=band,width_bins=width,trials=trials,p025=np.quantile(per,.025),
                        median=np.median(per),p975=np.quantile(per,.975),
                        boundary_hits=((per==TRIALS[0])|(per==TRIALS[-1])).sum()))
    return out


def screen(h,a):
    rows=[]
    for k in rank(a).seq:
        star=h[h.seq==k]
        row=dict(seq=k)
        for band,name in [(1,"g"),(2,"r")]:
            d=training(star,band,seq=k)
            ls,period,power=fit(d)
            row.update({name+"_days":period,name+"_power":power,name+"_n":len(d),
                        name+"_range":2*np.hypot(*ls.model_parameters(1/period)[-2:]),
                        name+"_span":d.t.max()-d.t.min()})
        row["min_power"]=min(row["r_power"],row["g_power"])
        row["min_range"]=min(row["r_range"],row["g_range"])
        rows.append(row)
    stats=pd.DataFrame(rows).sort_values("min_power",ascending=False)
    print(stats.head().round(3).to_string(index=False))
    print("Power rank",np.flatnonzero(stats.seq==SEQ)+1,"of",len(stats))
    return stats


def main(trials):
    h,a=sample()
    write_csv(screen(h,a),"period_screen")
    red,boot,variants=[],[],[]
    for band in [1,2]:
        d=training(h,band)
        ls,period,power=fit(d)
        t,y=d.t.to_numpy(),d.mag.to_numpy()
        amp,position=scan(y[None,:],basis(t,TRIALS),TRIALS)
        assert position[0]==period and abs(amp[0]-power)<1e-8
        for width in [10,15,25,30,40,60,90]:
            for omit in [0,*range(2018,2025)]:
                data=training(h[h.year!=omit],band,width=width)
                _,p,w=fit(data)
                variants.append(dict(band=band,width=width,omit=omit,n=len(data),days=p,power=w))
        red.extend(rednoise(t,y,band,trials))
        boot.extend(bootstrap(t,y,ls,period,band,min(trials,10000)))
    print(write_csv(red,"wave_noise").round(5).to_string(index=False))
    print(write_csv(boot,"wave_uncertainty").round(2).to_string(index=False))
    print(write_csv(variants,"wave_sensitivity").groupby("band").days.describe())


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--trials",type=int,default=50000)
    main(parser.parse_args().trials)
