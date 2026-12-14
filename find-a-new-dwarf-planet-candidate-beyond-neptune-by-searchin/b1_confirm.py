"""Forced independent 2018 measurements at the original B1 sky predictions."""
import pandas as pd
from b1_archive import folder
from decam_measure import measure


def run():
    d=pd.read_csv(folder/'archive.csv').rename(columns={'sigma':'sigmax'})
    rows=[]
    for r in d.itertuples():
        name=folder/'chips'/(r.id+'.target.fits')
        if not name.exists():continue
        z=measure(r,filename=name)
        print('control positions at least as strong',z['exceed'],'of',z['controls'])
        rows.append(z)
    if rows:
        pd.DataFrame(rows).to_csv(folder/'independent.csv',index=False)


if __name__=='__main__':run()
