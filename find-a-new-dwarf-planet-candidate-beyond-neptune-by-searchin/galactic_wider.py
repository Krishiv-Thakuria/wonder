"""Retest the plane pilot with looser axis ratio, PSF width, error and magnitude cuts."""
from galactic_fields import fields,exposures,base
from middle_pair import build,search,prepare,ROOT
import pandas as pd

pilot=[0,1,2,3,4,5,6,7,8,10,13,14,15]


def select(q):
    return q[(q['flags']==0)&(q.bsemi>.56*q.asemi)&(q.fwhm/q.seeing).between(.56,1.64)&
             (q.err<.17)&(q.V<23.1)].copy()


def run():
    folder=base/'relaxed'
    f=build(folder)
    exp=exposures().sort_values('mjd').reset_index(drop=True)
    table=fields()
    for r in table[table.tile.isin(pilot)].itertuples():
        if (ROOT/'halt').exists():break
        key=f'{r.tile:03d}'
        if (folder/(key+'.json')).exists():continue
        src=base/(key+'.csv.gz')
        if not src.exists():continue
        q=prepare(pd.read_csv(src),exp,wide=True)
        d=select(q)
        print('selected',key,len(q),len(d),flush=True)
        if len(d)>30000:continue
        search(f,key,q,d,(r.ra,r.dec),folder)


if __name__=='__main__':run()
