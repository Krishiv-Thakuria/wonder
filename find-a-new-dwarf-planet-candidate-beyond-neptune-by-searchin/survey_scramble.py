"""Estimate spurious links by translating each night's detections together."""
import argparse
import ctypes as ct
import json,time
import pandas as pd
import numpy as np
from survey_match import ROOT,build,coordinates
from survey_download import fields


def scrambled(fn,p,tile,mode,count):
    # Each local night receives one rigid tangent-plane translation.
    # This preserves within-night associations, magnitude, cadence and
    # projected angular rate, but breaks true links on separate nights.
    nights,ix=np.unique(np.floor(p[:,0]-.5),return_inverse=True)
    rng=np.random.default_rng(749203+tile)
    dest=ROOT/'scramble'
    dest.mkdir(exist_ok=True,parents=True)
    path=dest/f'{mode}-{tile:04d}.csv'
    if path.exists():
        old=pd.read_csv(path)
        output=old.to_dict('records')
    else:output=[]
    for i in range(count):
        rad=np.sqrt(rng.uniform(30**2,180**2,len(nights)))
        phase=rng.uniform(0,2*np.pi,len(nights))
        if i<len(output):continue
        shifted=p.copy()
        shifted[:,1:3]+=np.column_stack([rad*np.cos(phase),rad*np.sin(phase)])[ix]
        ctr=np.zeros(5,dtype='i8')
        code=fn(shifted.ctypes.data,len(shifted),b'/dev/null',ctr.ctypes.data,130.)
        if code:raise ValueError(('quad',code,ctr))
        output.append(dict(tile=tile,trial=i,mode=mode,endpoints=ctr[0],admitted=ctr[1],
                           triples=ctr[2],quads=ctr[3],passed=ctr[4]))
        tmp=path.with_suffix('.tmp')
        pd.DataFrame(output).to_csv(tmp,index=False)
        tmp.replace(path)
        if (ROOT/'halt').exists():break
    return sum(row['passed'] for row in output)


def run(count,stop,minutes):
    end=time.time()+60*minutes
    fs=[build(),build(True)]
    todo=set()
    while True:
        for tile,center in fields():
            if tile>=stop or tile in todo:continue
            if not (ROOT/'pairs'/f'{tile:04d}.json').exists():continue
            d=pd.read_csv(ROOT/'pairs'/f'{tile:04d}.sources.csv.bz2')
            p=coordinates(d,center[:2])
            for fn,mode in zip(fs,['pairs','paired']):
                if (ROOT/'halt').exists():return
                start=time.time()
                hits=scrambled(fn,p,tile,mode,count)
                print(mode,tile,count,hits,'sec',round(time.time()-start,1),flush=True)
            todo.add(tile)
        if time.time()>=end or (ROOT/'halt').exists():break
        time.sleep(45)


def report(count,stop):
    for mode in ['pairs','paired']:
        a=[]
        for path in sorted((ROOT/'scramble').glob(mode+'-*.csv')):
            d=pd.read_csv(path)
            tile=int(d.tile.iloc[0])
            unshift=ROOT/mode/f'{tile:04d}.json'
            if tile>=stop or len(d)<count or not unshift.exists():continue
            a.append([tile,json.loads(unshift.read_text())['passed'],*d.passed.values[:count]])
        if not a:continue
        v=np.array(a)
        s=v[:,2:].sum(axis=0)
        print(mode,'tiles',v[:,0],'original',v[:,1].sum(),'translated',s.tolist(),
              'mean',round(s.mean(),3),'range',s.min(),s.max())


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=16)
    p.add_argument('--stop',type=int,default=20)
    p.add_argument('--minutes',type=float,default=0.)
    p.add_argument('--report',action='store_true')
    args=p.parse_args()
    if not args.report:run(args.count,args.stop,args.minutes)
    report(args.count,args.stop)
