"""Inputs for a volume-selected search for warm reprocessed light."""
from pathlib import Path
import numpy as np
import pandas as pd
from common import C, O, fetch
DIR=C/'heat'
OUT=O/'heat'
FIG=Path('findings/heat')
for p in [DIR,OUT,FIG]:p.mkdir(exist_ok=True,parents=True)
VIZ='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
GCNS='J/A+A/649/A6/table1c'
FIELDS='GaiaEDR3,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,Gmag,BPmag,RPmag,RUWE,IPDfmp,WDprob,Jmag,e_Jmag,Hmag,e_Hmag,Ksmag,e_Ksmag,WISE,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,e_W3mag,W4mag,e_W4mag'


def catalog():
    p=fetch(DIR/'near.tsv',VIZ,params={'-source':GCNS,'-out.max':'unlimited','-out':FIELDS,
        'e_W4mag':'0.001..0.25'})
    a=pd.read_csv(p,sep='\t',comment='#',dtype=str,skipinitialspace=True)
    assert a.columns.tolist()==FIELDS.split(',')
    a=a.iloc[2:].copy()
    for k in a:
        if k not in ['WISE','GaiaEDR3']:a[k]=pd.to_numeric(a[k],errors='coerce')
    assert a.GaiaEDR3.is_unique and a.e_W4mag.between(.001,.25).all()
    a=a.reset_index(drop=True)
    if a.GaiaEDR3.iloc[3778]!='21174364863552000':
        raise ValueError('GCNS ordering differs from this release. Rebuild the target mapping before reusing cached matches.')
    return a


if __name__=='__main__':
    a=catalog()
    print(len(a),a.iloc[0].to_dict(),flush=True)
    print(a.describe().T[['count','min','50%','max']])
