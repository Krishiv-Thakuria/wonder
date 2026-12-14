"""Sequential, resumable acquisition of short-lived NSC sources."""
import argparse, gzip, json, time
import pandas as pd
import requests
from survey_api import ROOT, nsc, write, object_query

# Region 0 and 1 used to develop the search. A and B are near the ecliptic
# in the southern autumn footprint, C samples a deep neighboring field.
trial=[(38.7,-4.7,.28),(12.,-4.,.5),(.2,-.4,1.),(355.,-2.4,1.),(34.5,-4.9,.9)]

def fields():
    yield from enumerate(trial)
    file=ROOT/'fields.csv'
    if file.exists():
        for row in pd.read_csv(file).itertuples():
            yield int(row.tile), (row.ra,row.dec,row.radius)

def get(i,field):
    path=ROOT/'fields'/f'{i:04d}.csv.gz'
    if path.exists():return
    q=object_query(*field)
    t=time.time()
    data=nsc(q,timeout=325)
    if not data.startswith(b'id,ra,dec,mjd') or not data.endswith(b'\n'):
        raise ValueError('bad table '+str(data[:135]))
    if b'ERROR' in data or data.count(b'\n')-1 in (100000,250000,500000,1000000):
        raise ValueError('possible truncated result')
    write(path,data)
    print('saved',i,tuple(round(v,4) for v in field),'rows',data.count(b'\n')-1,
          'sec',round(time.time()-t,1),flush=True)

def run(stop, start=0, minutes=135):
    deadline=time.time()+60*minutes
    failures=0
    for i, field in fields():
        if i<start or (ROOT/'fields'/f'{i:04d}.csv.gz').exists():continue
        if i>=stop or time.time()>deadline or (ROOT/'halt').exists():break
        if sum(p.stat().st_size for p in (ROOT/'fields').glob('*.gz'))>2000000000:
            print('download limit reached')
            break
        try:
            get(i,field)
            failures=0
        except Exception as e:
            print('failed',i,type(e).__name__,str(e)[:115],flush=True)
            failures+=1
            if failures>=4 or (isinstance(e,requests.HTTPError) and e.response.status_code in (401,403,429)):
                break
            time.sleep(failures*20)
        time.sleep(12)
    print('acquisition finished',flush=True)

if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('--start',type=int,default=0)
    cli.add_argument('--stop',type=int,default=5)
    cli.add_argument('--minutes',type=float,default=135)
    a=cli.parse_args()
    run(a.stop,a.start,a.minutes)
