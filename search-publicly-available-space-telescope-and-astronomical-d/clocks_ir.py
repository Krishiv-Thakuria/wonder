"""Observations at predicted primary and secondary times in NEOWISE W1."""
import numpy as np
import pandas as pd
from infrared import wise,fit
from clocks import MONO,REPEAT,POS,report,profile
from controls import RESULT


def test(tic,b,d,firstonly=False):
    ra,dec=POS[tic]
    a=wise(False,ra,dec,str(tic),3.,firstonly=firstonly)
    print('position',tic,'N',len(a),'median separation',a.dist.median(),flush=True)
    records=[]
    for mode,z in d[d.used].groupby('secondary'):
        t0=b[0]-(b[2] if mode else 0.)
        width=z.width.median()/b[1]
        a['phase']=((a.t-t0)/b[1]+.5)%1-.5
        # Same fixed shape as optical fit, allow a magnitude coefficient.
        a['template']=profile(a.phase.to_numpy(),0.,width)
        print('mode',mode,'weight sum',a.template.sum(),flush=True)
        print(a[a.template>.2][['t','phase','template','w1mpro','w1sigmpro']].round(5).to_string(index=False))
        if (a.template>.2).sum()<2:
            records.append(dict(tic=tic,mode=mode,N=len(a),support=int((a.template>.2).sum())))
            continue
        r=fit(a,width,'w1',seed=7294,trials=20000,power=2.45)
        records.append(dict(tic=tic,mode=mode,support=int((a.template>.2).sum()),**r))
    return records


if __name__=='__main__':
    rows=[]
    for k in [MONO,REPEAT]:
        d,_,b,_=report(k)
        for first in [False,True]:
            rows.extend(dict(firstonly=first,**row) for row in test(k,b,d,first))
    s=pd.DataFrame(rows)
    print(s.to_string(index=False))
    s.to_csv(RESULT/'clock_infrared.csv',index=False,float_format='%.10g')
