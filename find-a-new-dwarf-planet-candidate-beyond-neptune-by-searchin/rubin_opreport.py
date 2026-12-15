"""Summarize the first six long-window fields and replay both apparitions."""
from rubin_opjoin import *
from rubin_opfit import evaluate
import json


def freeze():
    records=[]
    for i in range(27,33):
        w=stream/f'{i:03d}'
        a,b,c=[json.loads((w/key).read_text()) for key in ['sample.json','op-seed.json','op-done.json']]
        records.append({**a,**c,'endpoints':b[0],'kinematic':b[1]})
    pd.DataFrame(records).to_csv(saved/'op-first.csv',index=False)


def report():
    d=pd.read_csv(saved/'op-first.csv')
    print('totals',d[['received','kept','endpoints','kinematic','seeds','quadruples','accepted']].sum().to_dict(),flush=True)
    for i in (27,29,32):
        old,a,b=load(i,0,'',False)
        sol=join(i,0,b['name'],False)
        # The four-night screen can constrain the sky position while
        # leaving the radial velocity weakly determined. Reconstruct
        # the later-season fit with no 2025 observations.
        g,x=evaluate(a,sol.state,b.epoch)
        print('2026 alone',i,len(a),'days',a.utc.astype(int).nunique(),'span',np.ptp(a.utc),'RMS',round(g.rms,5),
              'largest omission error',x.hold.max(),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--freeze',action='store_true')
    if p.parse_args().freeze:freeze()
    report()
