"""Prospective test of the PS1 visit filter on fields outside the six pilots."""
from pan_cadence import work,root,solo,distance,ROOT
from pan_review import review
from pan_exact import sources
from pathlib import Path
import pandas as pd,numpy as np,time,json,argparse
base=Path('measurements')
def targets(i):
    t=work/f'{i:03d}'
    a=pd.read_csv(t/'positions.csv')
    a=a[a.nDetections>1].drop_duplicates('objID').sort_values('objID')
    a['tile']=i
    a['dt']=distance(a.mjd.values,solo(i).mjd.values)
    return a[['tile','objID','nDetections','mjd','dt']]
def plan():
    for p in sorted(work.glob('???/orbits.csv')):
        if not (p.parent/'stats.json').exists():continue
        i=int(p.parent.name)
        if i<6:continue
        # Freeze the first 40 per field by ID, independent of label and residual.
        yield from targets(i).head(40).itertuples(index=False)
def visit(deadline):
    seen=set()
    failures=0
    while True:
        for p in sorted(root.glob('???/orbits.csv')):
            i=int(p.parent.name)
            if not (p.parent/'stats.json').exists():continue
            r=pd.read_csv(p)
            for k in r[(r.hold<1.10)&(r.rms<.23)].sort_values('hold').index[:4]:
                if (p.parent/f'pan-{i}-{k}-review.json').exists() or (p,k) in seen:continue
                seen.add((p,k))
                if (ROOT/'halt').exists() or (work/'stop').exists():return
                try:
                    print('predict',i,k,flush=True)
                    review(i,k,root,True)
                    failures=0
                except Exception as e:
                    print('review issue',str(e)[:105],flush=True)
                    if getattr(getattr(e,'response',None),'status_code',0) in [401,403,429]:return
                    failures+=1
                    if failures>=3:return
                    time.sleep(50)
                time.sleep(12)
        for r in plan():
            if (ROOT/'halt').exists() or (work/'stop').exists() or time.monotonic()>=deadline:return
            if r.objID in seen:continue
            seen.add(r.objID)
            try:
                x=sources([r.objID])
                print('sample',r.tile,r.objID,r.dt,abs(x.obsTime-r.mjd).min(),flush=True)
                failures=0
            except Exception as e:
                print('error',str(e)[:100],flush=True)
                failures+=1
                if failures>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(60)
            if len(seen)%25==0:break
        if time.monotonic()>deadline:return
        time.sleep(45)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=60.)
    visit(time.monotonic()+p.parse_args().minutes*60)
