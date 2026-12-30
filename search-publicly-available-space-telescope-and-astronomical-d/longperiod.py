"""Extension to sparse trains of transits from 2.5 to 10 days."""
import argparse
import json
import time
import numpy as np
import pandas as pd
from periodic import prepare,fold
from validate import scramble
from scan import read,sample,dump,C,O

A,B=900,3599
D=O/'longperiod'
D.mkdir(exist_ok=True)


def offsets(m,d):
    # Invert the exact integer drifts assigned to input rows in fold.cpp.
    if m==1: return np.zeros(1,dtype=int)
    half=offsets(m//2,d//2)
    return np.r_[half,half+(d+1)//2]


def event_stats(x,base,peak,sign):
    score,p,j,k,n=peak
    j,k=int(j),int(k)
    if k==0:return dict(score=0.)
    m=2
    while base*m<len(x):m*=2
    d=round((p-base)*(m-1))
    shifts=offsets(m,d)
    i=np.arange(m)[:,None]*base+((j+shifts[:,None]+np.arange(k)[None,:])%base)
    i=np.sort(i[i<len(x)])
    i=i[x[i,1]>0]
    v=x[i,0].astype(float)*sign
    count=x[i,1].astype(float)
    assert np.isclose(count.sum(),n)
    assert np.isclose(v.sum()/np.sqrt(n),score,atol=2e-4)
    # Do not count a window split by wrapping or missing data as two transits.
    groups=np.cumsum(np.r_[True,np.diff(i)>2*k])-1
    z=np.bincount(groups,weights=v)
    w=np.bincount(groups,weights=count)
    mx=z.argmax()
    loo=(z.sum()-z[mx])/np.sqrt(max(1,w.sum()-w[mx]))
    return dict(score=score,period=p/360.,minutes=k*4,n=int(n),
                epochs=len(z),supported=int(np.sum(z/np.sqrt(w)>2.)),
                top_share=z[mx]/z.sum(),leave_out=loo,phase_bin=j,base=int(base),
                drift=d,first_bin=int(i[0]))


def best(x):
    curve=fold(x,A,B)
    result=[]
    for side,sign in [(0,1),(1,-1)]:
        i=curve[:,side,0].argmax()
        result.append(dict(sign=sign,**event_stats(x,A+i,curve[i,side],sign)))
    return result


def run(path):
    meta,t,cad,ok,f,e=read(path)
    if ok.sum()<500:return []
    x=prepare(t,cad,ok,f,e)
    r=best(x)
    rng=np.random.default_rng([20261231,meta['tic'],meta['sector']])
    fake=best(scramble(x,rng))
    return [dict(null=label,**rec) for label,rows in [(False,r),(True,fake)] for rec in rows]


def collect(data):
    out=[]
    for obs in data.itertuples():
        p=D/(obs.product+'.json')
        if not p.exists():continue
        out.extend(dict(tic=obs.tic,sector=obs.sector,**r) for r in json.loads(p.read_text()))
    if not out:return
    frame=pd.DataFrame(out)
    frame.to_csv(O/'longperiod.csv',index=False)
    print(frame.groupby(['null','sign']).score.describe().round(3))
    print(frame[(frame.sign==1)&~frame['null']].nlargest(8,'score').round(3).to_string(index=False))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--watch',action='store_true')
    ap.add_argument('--summarize',action='store_true')
    args=ap.parse_args()
    data=sample()
    if not args.summarize:
        start=time.time()
        for i,name in enumerate(data['product']):
            path=C/'lc'/name
            out=D/(name+'.json')
            if out.exists(): continue
            while args.watch and not path.exists():time.sleep(8)
            if path.exists():
                dump(run(path),out)
                if (i+1)%100==0 or i<3: print(i+1,round(time.time()-start,1),flush=True)
    collect(data)
