"""Test survey associations for repeated neighbours and foreground objects."""
import argparse,time
from galactic_case import folder
from season_identify import lookup,hits
import galactic_ref as ref
import pandas as pd


def run(label):
    w=folder/label
    d=pd.read_csv(w/'input.csv')
    ref.folder=w
    ref.model=lambda live:(d,None)
    try:ref.run()
    except Exception as e:print('neighbours unavailable',str(e)[:80])
    site=w/'skybot'
    site.mkdir(exist_ok=True)
    for r in d.itertuples():
        try:print(r.id,lookup(r,site)[:80],flush=True)
        except Exception as e:print(r.id,'unavailable',str(e)[:80])
        time.sleep(12)
    m=hits(d,site)
    if m:pd.DataFrame(m).to_csv(w/'foreground.csv',index=False)
    print(m)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('label',nargs='?',default='030-3824-26855')
    run(p.parse_args().label)
