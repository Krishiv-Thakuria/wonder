"""Test *whole* competing groups before accepting a linkage."""
import pandas as pd, numpy as np
from survey_b1 import target,folder
from sky import rows,norm,elements
from b1_orbit import solve
from types import SimpleNamespace


def run():
    d,f=target()
    d['station']='W84'
    tab=pd.read_csv(folder/'itf-links.csv').sort_values('rms')
    seeds=pd.read_csv(folder/'itf-seeds.csv')
    reg=pd.read_csv(folder/'itf-corridor.csv')
    w=rows()
    seen=set()
    out=[]
    for r in tab.itertuples():
        a,b=seeds.iloc[r.first],reg.iloc[r.second]
        if a.id==b.id:continue
        label=tuple(sorted((a.id.strip(),b.id.strip())))
        if label in seen:continue
        seen.add(label)
        groups=[]
        for v in (a,b):
            j=w[(w['name']==v.id.encode())&(w['code']==v.station.encode())&
                (abs(w['mjd']-v.mjd)<.5)]
            assert len(j)>0
            groups.append(pd.DataFrame(dict(mjd=j['mjd'],ra=j['ra'],dec=j['dec'],station=v.station)))
        z=pd.concat([d,*groups],ignore_index=True)
        init=SimpleNamespace(state=a[['x','y','z','vx','vy','vz']].values.astype(float),
                             epoch=f.epoch)
        g=solve(z,init)
        rec=dict(first=label[0],second=label[1],n=len(z),rms=g.rms,max=max(norm(g.res)),
                 q=elements(g.state)['q'],a=elements(g.state)['a'])
        out.append(rec)
        print(label,len(z),'rms',round(g.rms,4),'max',round(rec['max'],4),'a',round(rec['a'],3),flush=True)
    pd.DataFrame(out).to_csv(folder/'alternatives.csv',index=False)


if __name__=='__main__':run()
