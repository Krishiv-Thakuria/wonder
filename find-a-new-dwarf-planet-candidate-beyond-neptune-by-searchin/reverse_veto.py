"""Check the longest modern track in bright fits for persistent counterparts."""
from survey_conflicts import shortlist,points,stationary,folder,ROOT
import numpy as np,pandas as pd
import time,argparse


def check(limit,minutes):
    end=time.time()+60*minutes
    report=folder/'veto.csv'
    data=pd.read_csv(report,dtype={'label':str}).to_dict('records') if report.exists() else []
    visited=set(r['key'] for r in data)
    while True:
        x=shortlist()
        if len(x):
            for r in x.sort_values(['spread','hold']).itertuples():
                if r.key in visited or r.H>5.95 or r.spread>2.5:continue
                a=np.load(folder/(r.key+'.npz'))['train']
                labels=np.char.strip(np.char.decode(a['name']))
                # Prefer the group with most measurements, break ties by date.
                name=max(np.unique(labels),key=lambda k:(sum(labels==k),max(a['mjd'][labels==k])))
                k,n,ra,dec=next(z for z in points(r) if z[1]==name)
                row=dict(key=r.key,name=name,label=k,ra=ra,dec=dec,hold=r.hold,H=r.H)
                try:row.update(stationary(k,ra,dec))
                except Exception as e:
                    print('failed',k,type(e).__name__,flush=True)
                    time.sleep(25)
                data.append(row)
                visited.add(r.key)
                print(r.key,name,'distance',row.get('distance'),flush=True)
                pd.DataFrame(data).to_csv(report,index=False)
                if len(data)>=limit or (ROOT/'halt').exists() or (minutes and time.time()>end):return
        if not minutes or time.time()>end or (ROOT/'halt').exists():return
        time.sleep(60)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=100)
    p.add_argument('--minutes',type=float,default=0)
    a=p.parse_args()
    check(a.limit,a.minutes)
