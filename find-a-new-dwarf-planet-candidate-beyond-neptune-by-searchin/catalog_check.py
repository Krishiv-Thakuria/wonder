"""Additional identity screens for the S002102 orbit."""
from sky import DATA,MU,kernel,AU,DAY0,planet,elements
from identify import ident
from astropy.time import Time
import numpy as np,pandas as pd

def screen():
    tab=pd.read_csv(DATA/'detectors.csv')
    edge=pd.read_csv(DATA/'edge.csv')
    rows=[tab[tab.id=='decam-828155-N9'].iloc[0],edge.iloc[0]]
    for r in rows:
        for kind in ['a','c']:
            try:
                reply=ident('w84-'+str(int(r.mjd)),r.mjd,'W84',r.ra,r.dec,kind=kind)
                print(int(r.mjd),kind,reply.get('data_second_pass'),reply.get('warning'),flush=True)
            except Exception as e:print('no response',str(e)[:180],flush=True)

def angles(f):
    # SkyDex describes the catalog as barycentric. Check whether a simple
    # frame change could account for the two unusual angular differences.
    times=np.arange(56367.,61400.,7.)
    state=f.g.integrate(f.state,f.epoch,times.min(),times.max())(times)[:,:6]
    sol=np.hstack([x.T/AU for x in kernel()[0,10].compute_and_differentiate(DAY0,times)])
    for frame in ('barycentric','heliocentric'):
        tab=pd.DataFrame([elements(y) if frame=='barycentric' else elements(y-s,MU)
                          for y,s in zip(state,sol)])
        tab['epoch']=Time(times,format='mjd').isot
        print(frame)
        print(tab[['node','argperi','a','e','q','inc']].agg(['min','max']).round(5))
        dist=np.hypot(tab.node-224.057,tab.argperi-55.712)
        print('closest in angle',tab.iloc[dist.argmin()].to_dict())
if __name__=='__main__':screen()
