"""Check the larger bright-alert cones against the MPC and prior Rubin work."""
import rubin_within_prior as prior
from rubin_brighter import area
from rubin_within_check import test
import pandas as pd
def check():
    prior.out=area
    prior.prepare(('2025 ', '2015 KY162'))
    for p in sorted((area/'prior').glob('*-summary.csv')):
        key=p.name.split('-summary')[0]
        def load(tag):return pd.read_csv(p.parent/f'{key}-{tag}.csv')
        a=load('summary').iloc[0]
        print(key,a['name'],a.n,a.extra,a.newnight,a.rms,a.worst,a.span,flush=True)
        if a.worst<1.5 and not (a.prior+a.mpc):
            t=test(load('old'),load('detections'),load('initial').iloc[0])
            print(t[['utc','miss','sigma']].round(3).to_string(index=False))
if __name__=='__main__':check()
