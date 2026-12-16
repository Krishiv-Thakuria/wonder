"""Fetch and parse the two JPL Small-Body Element Tables for prior checks."""
from survey_api import ROOT
from sky import EQ2ECL,MU,AS,DAY0,planet,kernel,AU
from pathlib import Path
import requests,hashlib,gzip,time
import numpy as np,pandas as pd

directory=ROOT/'element-checks'
def acquire(name):
    assert name in ('NUMBR','UNNUM')
    directory.mkdir(exist_ok=True)
    p=directory/('ELEMENTS.'+name+'.gz')
    if not p.exists():
        if (ROOT/'halt').exists():raise SystemExit
        u='https://ssd.jpl.nasa.gov/dat/'+p.name
        tmp=p.with_suffix('.part')
        with requests.get(u,stream=True,timeout=(25,150)) as r:
            r.raise_for_status()
            with tmp.open('wb') as fp:
                for b in r.iter_content(131072):
                    if (ROOT/'halt').exists():raise SystemExit
                    fp.write(b)
                    if fp.tell()>65000000:raise ValueError('check length')
            if 'Content-Length' in r.headers:assert tmp.stat().st_size==int(r.headers['Content-Length'])
        with gzip.open(tmp,'rb') as fp:
            assert b'Epoch' in fp.readline()
            while fp.read(1<<20):pass
        tmp.replace(p)
    print(name,p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
    return p

if __name__=='__main__':
    for name in ('NUMBR','UNNUM'):
        p=acquire(name)
        with gzip.open(p,'rt',encoding='latin-1') as fp:
            for _ in range(3):print(fp.readline().rstrip())
        time.sleep(8)

def read(name='NUMBR',limit=None):
    # Use the divider to get widths. Some designations include spaces.
    p=acquire(name)
    import re
    with gzip.open(p,'rb') as f:
        titles=f.readline().split()
        spans=[m.span() for m in re.finditer(rb'-+',f.readline())]
        assert len(titles)==len(spans) and titles[-1]==b'Ref'
        start=1 if name=='NUMBR' else 0
        assert titles[start+1]==b'Epoch'
        types=['label','epoch','a','e','i','omega','node','M','H']
        rows=[]
        for j,line in enumerate(f):
            if limit and j>=limit:break
            first=line[slice(*spans[0])].strip().decode('latin-1')
            try:vals=[float(line[slice(*z)]) for z in spans[start+1:start+9]]
            except ValueError:continue
            if not first or not 0<=vals[2]<1. or vals[1]<=0:continue
            rows.append((first,*vals))
    return pd.DataFrame.from_records(rows,columns=types)

def state(tbl):
    assert tbl.epoch.nunique()==1
    t=tbl.epoch.iat[0]
    a=tbl.a.to_numpy()
    e=tbl.e.to_numpy()
    i,w,n,m=np.deg2rad(tbl[['i','omega','node','M']].to_numpy()).T
    c,s=np.cos,np.sin
    b=np.column_stack([c(n),s(n),np.zeros_like(n)])
    g=np.column_stack([-s(n)*c(i),c(n)*c(i),s(i)])
    P=(b*c(w)[:,None]+g*s(w)[:,None])@EQ2ECL
    Q=(-b*s(w)[:,None]+g*c(w)[:,None])@EQ2ECL
    m=(m+np.pi)%(2*np.pi)-np.pi
    E=m+.85*e*np.sign(m)
    for k in range(14):
        step=(E-e*s(E)-m)/(1.-e*c(E))
        E-=step
        if np.max(abs(step))<1.e-12:break
    assert max(abs(E-e*s(E)-m))<1.e-9
    h=np.sqrt(1-e**2)
    pos=P*(a*(c(E)-e))[:,None]+Q*(a*h*s(E))[:,None]
    vel=(-P*s(E)[:,None]+Q*(h*c(E))[:,None])*(np.sqrt(MU/a)/(1.-e*c(E)))[:,None]
    r,v=kernel()[0,10].compute_and_differentiate(DAY0,t)
    return np.ascontiguousarray(np.column_stack([pos+r/AU,vel+v/AU]),dtype='f8')
