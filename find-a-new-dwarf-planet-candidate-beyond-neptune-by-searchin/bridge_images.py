"""Independent PS1 image tests of field 56 three-season solutions."""
import argparse,time
from pathlib import Path
import pandas as pd,numpy as np
from bridge_audit import cosmos
from orbit import Fit
from fink_tests import images
from sky import elements,norm
from survey_api import ROOT

sample=Path('measurements/bridge56.csv')


def data(frozen):
    if frozen:
        w=pd.read_csv(sample)
        for label,d in w.groupby('path'):
            r=d.iloc[0]
            yield label,d,r.epoch,r[['x','y','z','vx','vy','vz']].values.astype(float)
    else:
        a=pd.read_csv(cosmos/'audit.csv')
        a=a[(a.hold<1)&(a.fast==0)]
        a['signature']=a.ids.str.split().map(lambda x:' '.join(sorted(x)))
        a=a.sort_values('hold').drop_duplicates('signature')
        for r in a.itertuples():
            d=pd.read_csv(cosmos/(r.key+'.csv'))
            s=np.load(cosmos/(r.key+'.npz'))
            yield r.key,d,float(s['epoch']),s['state']


def run(frozen,n,limit):
    w=[]
    for i,(key,d,t,st) in enumerate(data(frozen)):
        if i>=limit or (ROOT/'halt').exists():break
        f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.2,epoch=t,limits=(53000,62500)).solve(st)
        print(key,'r',elements(f.state)['r'],'rms',f.rms,'median V',d.V.median(),flush=True)
        d=d.copy()
        d['path']=key
        d['epoch']=f.epoch
        for col,x in zip(['x','y','z','vx','vy','vz'],f.state):d[col]=x
        w.append(d)
        if not frozen:pd.concat(w,ignore_index=True).to_csv(cosmos/'sample.csv',index=False)
        if not n:continue
        folder=cosmos/key
        folder.mkdir(parents=True,exist_ok=True)
        try:images(f,folder,n)
        except Exception as exc:
            print('unavailable',key,repr(exc)[:150],flush=True)
            time.sleep(15)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    p.add_argument('--frames',type=int,default=32)
    p.add_argument('--limit',type=int,default=6)
    a=p.parse_args()
    run(a.frozen,a.frames,a.limit)
