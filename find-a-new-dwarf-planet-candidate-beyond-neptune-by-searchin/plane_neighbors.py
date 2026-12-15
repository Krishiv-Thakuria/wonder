"""Retrieve the catalog histories for any close single-visit coincidences."""
import argparse,re
import pandas as pd
from galactic_case import folder
from survey_api import nsc

def run(label):
    w=folder/label
    m=pd.read_csv(w/'individual.csv')
    ids=sorted(m.loc[m.offset<1.5,'objectid'].unique())
    if not ids:return
    assert all(re.fullmatch(r'\d+_\d+',x) for x in ids)
    sql='select id,ra,dec,mjd,ndet,deltamjd,flags from nsc_dr2.object where id in ('+','.join(map(repr,ids))+')'
    raw=nsc(sql)
    print(raw.decode()[:1000])
    (w/'repeat.csv').write_bytes(raw)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',nargs='?',default='030-3824-26855')
    run(p.parse_args().label)
