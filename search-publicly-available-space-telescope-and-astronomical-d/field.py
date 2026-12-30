"""Look up field stars for ambiguous signals. Cache public catalog queries."""
import numpy as np
import pandas as pd
from common import C,fetch
from targets import vizier
from download import sample
from products import url


def target(tic,sector):
    d=sample()
    return d[(d.tic==tic)&(d.sector==sector)].iloc[0]


def neighbors(row):
    path=vizier(C/f"field/{row.tic}.tsv",field="Source",
        params={"-source":"I/355/gaiadr3","-out":"Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag,BP-RP,VarFlag",
                "-c":f"{row.RA_ICRS:.8f} {row.DE_ICRS:+.8f}","-c.rs":150,"-out.max":2000,
                "Gmag":"<19","-sort":"Gmag"},interval=2.)
    d=pd.read_csv(path,sep='\t',comment='#',dtype=str).iloc[2:].copy()
    d['Source']=d['Source'].str.strip()
    for col in ['RA_ICRS','DE_ICRS','pmRA','pmDE','Gmag','BP-RP']:
        d[col]=pd.to_numeric(d[col],errors='coerce')
    return d


def coords(d,btjd):
    dt=2000+(btjd+5455.)/365.25-2016
    ra=d.RA_ICRS+dt*d.pmRA.fillna(0)/3.6e6/np.cos(np.deg2rad(d.DE_ICRS))
    dec=d.DE_ICRS+dt*d.pmDE.fillna(0)/3.6e6
    return ra,dec


def pixels(row):
    name=row['product'].replace('_lc.','_tp.')
    return fetch(C/'tpf'/name,url(name),fits=True,interval=1.)
