"""Calibrate the whole-season consistency check on the verified injections."""
import os,subprocess,sys
from sky import DATA,rows
from fourth import load_seeds
from season_veto import check
from bridge import keys
import numpy as np,pandas as pd

def run():
    seeds,_=load_seeds('mixed')
    x=rows()
    injected=x[x['line']>=100000000]
    labels=np.char.strip(injected['name']).astype(str)
    accepted=pd.read_csv(DATA/'mixed/decoded.csv')
    records=[]
    for row in accepted.itertuples():
        r=seeds.loc[row.seed]
        for kind,visits in [('triplet',row.labels),('extended',row.labels+' '+row.other)]:
            a=injected[np.isin(labels,visits.split())]
            res=check((kind,row.seed,a[np.argsort(a['mjd'])],r.epoch,r[keys].values.astype(float)))
            for entry in res:entry['name']=row.decoded
            records.extend(res)
    d=pd.DataFrame(records)
    d.to_csv(DATA/'control_seasons.csv',index=False)
    result=d.groupby(['name','tag','seed']).agg(seasons=('season','size'),complete=('rms','count'),
      max_rms=('rms','max'),max_sigma=('sigma','max'),all_bound=('bound','all'))
    print(result.round(4).to_string())

if __name__=='__main__':
    if '--prepared' in sys.argv:run()
    else:
        env=dict(os.environ,SKY_DATA=str((DATA/'mixed-control').resolve()))
        subprocess.run([sys.executable,'-u','control_seasons.py','--prepared'],env=env,check=True)
