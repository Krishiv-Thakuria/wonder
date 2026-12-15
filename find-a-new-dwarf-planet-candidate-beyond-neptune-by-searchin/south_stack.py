"""Independent pre-2015 Pan-STARRS1 frames for dense-field edge-pair tests."""
import time,argparse
from pathlib import Path
import numpy as np,pandas as pd
from south_chunks import folder,ROOT
from south_audit import passing,Fit,cols
from fink_tests import images


def run(block,case,number):
    w=folder/f'{block:05d}'
    j,s,d=next(x for x in passing(56,w) if x[0]==case)
    f=Fit(d.mjd.values,'W84',d.ra.values,d.dec.values,.2,epoch=s.epoch,
          limits=(53000,62500)).solve(s[cols].to_numpy(dtype=float))
    dest=w/f'fit{j}'/'ps1'
    dest.mkdir(parents=True,exist_ok=True)
    print('field',block,j,s.r,'V',d.V.median(),flush=True)
    images(f,dest,number)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('block',type=int)
    p.add_argument('case',type=int)
    p.add_argument('--count',type=int,default=22)
    a=p.parse_args()
    if not (ROOT/'halt').exists():run(a.block,a.case,a.count)
