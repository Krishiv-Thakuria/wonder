"""Apply the wider three-season method beyond the 13-field pilot."""
import time,json,argparse
import pandas as pd,numpy as np
from galactic_fields import fields,exposures,base
from galactic_wider import pilot,select
from middle_pair import build,search,prepare,ROOT
from galactic_case import folder


def run(minutes,maximum=30000):
    table=fields()
    f=build(folder)
    exp=exposures().sort_values('mjd').reset_index(drop=True)
    end=time.monotonic()+minutes*60
    failed=set()
    while True:
        for r in table[~table.tile.isin(pilot)].itertuples():
            if (ROOT/'halt').exists():return
            key=f'{r.tile:03d}'
            p=base/(key+'.csv.gz')
            if not p.exists() or (folder/(key+'.json')).exists() or key in failed:continue
            q=prepare(pd.read_csv(p),exp,wide=True)
            d=select(q)
            print('selected',key,len(q),len(d),flush=True)
            if len(d)>maximum:
                failed.add(key)
                print('dense',key,len(d),flush=True)
                continue
            try:search(f,key,q,d,(r.ra,r.dec),folder)
            except RuntimeError as err:
                failed.add(key)
                print('limit',key,str(err)[:160],flush=True)
        if time.monotonic()>=end:return
        time.sleep(60)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--minutes',type=float,default=0)
    cli.add_argument('--maximum',type=int,default=30000)
    args=cli.parse_args()
    run(args.minutes,args.maximum)
