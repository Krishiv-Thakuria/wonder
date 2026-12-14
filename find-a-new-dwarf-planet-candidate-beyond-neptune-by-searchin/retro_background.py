"""Compare the strongest retrograde-path DECam fluxes at fixed sky positions."""
from legacy import frames,score
from sky import DATA
from refine import centroid
import pandas as pd,numpy as np

def run():
    for seed in (257140,290428):
        path=DATA/f'hits-near_brief_{seed}.csv'
        if not path.exists():continue
        table=pd.read_csv(path)
        for row in table[table.sn>=4].itertuples():
            pos=(row.ra,row.dec)
            comp=[]
            for frame in frames(DATA/'legacy'/(row.tag+'.tgz')):
                r=score(frame,pos)
                if r is None:continue
                result=centroid(frame,pos) if r['sn']>3 else {}
                comp.append({**r,**{'centroid_'+k:v for k,v in (result or {}).items()}})
            d=pd.DataFrame(comp)
            d.to_csv(DATA/f'fixed-field-{row.exp}.csv',index=False)
            print('seed',seed,'target exp',row.exp,'ranks',row.exceed,row.n)
            ref=d[abs(d.mjd-row.mjd)>2]
            print(ref.groupby('band').sn.agg(['count','min','median','max']).round(3))
            print(d.nlargest(6,'sn').round(4).to_string(index=False))
if __name__=='__main__':run()
