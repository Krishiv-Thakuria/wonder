"""Use the original four-dimensional tree on a velocity-ranked subsample.

Compare the remote checks against the all-seed cube index and examine
extra positions closer in time. All subsets are explicitly identified.
"""
from sky import DATA
from quick import measure
from verify_visits import run
import pandas as pd,numpy as np,shutil

def verify():
    folder=DATA/'wide'
    a=pd.read_csv(folder/'batch0.csv')
    e=pd.read_csv(folder/'extra.csv')
    idx=a.seed.to_numpy()
    far=e[e.gap>140].copy()
    if (DATA/'pivot'/'cube.csv').exists():
        full=pd.read_csv(DATA/'pivot'/'cube.csv')
        remote=full[full.seed.isin(idx)]
        far['seed']=idx[far.seed]
        comp=far.merge(remote,on=['seed','row'],how='outer',indicator=True)
        print('remote comparison',comp._merge.value_counts())
        print('largest separation discrepancy',abs(comp.sep_x-comp.sep_y).max())
    # Retain entire sets of close-epoch matches together for each orbit.
    # These are additional measurements, often in the same season as a seed.
    close=e[e.gap<=140]
    print('all additional',e.seed.nunique(),'remote',far.seed.nunique(),'near dates',close.seed.nunique(),
          'near and within 1 arcsec',close[close.sep<1].seed.nunique(),flush=True)
    close.to_csv(folder/'cube.csv',index=False)
    measure('wide',16.)
    run('wide',strict=True)

if __name__=='__main__':verify()
