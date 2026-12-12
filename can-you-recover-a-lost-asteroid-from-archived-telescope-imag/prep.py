"""Fetch the precise subset of public images used in the archived evidence run."""
from evidence_run import *
import argparse

def prep(all_frames=False):
    ledger={r['ff']:r for r in csv.DictReader((HERE/'coverage.csv').open())}; failures=[]
    for h in loadjson('exposures.json'):
        key=h['filefracday'];r=ledger.get(key,{});f,g,p=files(h)
        for fn,dest,needed in [(fetch,f,h['training'] or r.get('science')=='True'),(reference,g,h['training'] or r.get('ztf_test') in ('hit','miss')),(ps1.ps1,p,not h['training'] and r.get('ps1_test') in ('hit','miss'))]:
            if dest.exists() or not (needed or (all_frames and fn!=ps1.ps1)): continue
            for delay in (0,30,90):
                time.sleep(delay)
                try:fn(h);print('fetched',dest,flush=True);break
                except Exception as error:print(key,fn.__name__,error,flush=True)
            else: failures.append(str(dest))
            time.sleep(5)
    if failures:raise SystemExit('Unavailable files, retry later to resume: '+str(failures))
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--all',action='store_true');prep(parser.parse_args().all)
