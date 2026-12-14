"""Check remaining seconds-scale associations with stationary and moving catalogs."""
from survivors import candidate,examine
from survivor_ps1 import additional
from stationary import catalog
from known import Catalog,intersections
from identify import ident
from sky import DATA,vec,lonlat,norm,AS
from astropy.time import Time
import numpy as np,pandas as pd

def run():
    cat=Catalog()
    queue=[]
    for tag,seed in additional:
        examine(tag,seed)
        g,x,st=candidate(tag,seed)
        hits=intersections(g.state,g.epoch)
        extra=hits[~hits.mjd.isin(x['mjd'])]
        print('extra',seed,len(extra),extra.nsmallest(5,'sep').to_string(index=False),flush=True)
        for name in np.unique(x['name']):
            group=x[x['name']==name]
            code=group['code'][0].decode()
            label=name.decode().strip()
            rd=lonlat(vec(group['ra'],group['dec']).mean(axis=0))
            t=group['mjd'].mean()
            print('stationary test',seed,label,code,cat.near(t,code,*rd,1),flush=True)
            try:catalog(label,rd)
            except Exception as err:print('PS1 unavailable',repr(err)[:100])
            queue.append((label,t,code,*rd))
    for label,t,code,ra,dec in sorted(queue,key=lambda x:x[2]!='T09'):
        try:
            entry=ident('sec-'+label,t,code,ra,dec,width=.012,kind='a')
            print('JPL',label,entry.get('data_second_pass'),entry.get('warning'),flush=True)
        except Exception as err:print('JPL unavailable',label,str(err)[:110],flush=True)
if __name__=='__main__':run()
