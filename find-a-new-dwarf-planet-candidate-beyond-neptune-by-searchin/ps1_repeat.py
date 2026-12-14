"""Repeat a fixed, pre-PS1 orbit prediction on every remaining PS1 exposure."""
import numpy as np,pandas as pd,argparse,time
from fink_decams import three_model,ROOT
from ps1 import retrieve
from second_stack import measure

def run(tag):
    p=next(ROOT.glob('cone*/'+tag+'-three.npz')).parent
    folder=p/(tag+'-warps')
    before=pd.read_csv(folder/'requested.csv')
    allrows=pd.read_csv(folder/'ps1.csv')
    d=allrows[(allrows.badflag==0)&~allrows.mjd.round(5).isin(before.mjd.round(5))].copy()
    print(tag,len(d),'other exposures, new nights',sum(~d.mjd.astype(int).isin(before.mjd.astype(int))),flush=True)
    d.to_csv(folder/'more-requests.csv',index=False)
    f=three_model(p,tag)
    for j,r in enumerate(d.itertuples()):
        try:retrieve(r,320,folder)
        except Exception as e:
            print('skip',j,type(e).__name__,flush=True)
            time.sleep(5)
        if j%10==9:print('requested',j+1,flush=True)
    measure(f,d,folder,'remaining',np.array([0.]),{'g':23.5,'r':22.7,'i':22.4,'z':22.3,'y':22.25})
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag',nargs='?',default='2025_MA352',choices=['2025_MA352','2025_MG352'])
    run(p.parse_args().tag)
