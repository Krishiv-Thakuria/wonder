"""Resolve each single and multiple detection into its constituent PS1 exposures."""
from pan_isolated import *
from pan_review import review,check
from pathlib import Path
saved=Path('measurements')
def collect():
    nfail=0
    for path in sorted(work.glob('???/orbits.csv')):
        tile=int(path.parent.name)
        for k in range(len(pd.read_csv(path))):
            if (ROOT/'halt').exists() or (work/'stop').exists():return
            if (path.parent/f'pan-{tile}-{k}-review.json').exists():continue
            print('testing',tile,k,flush=True)
            try:
                review(tile,k,work,True)
                nfail=0
            except Exception as e:
                nfail+=1
                print(type(e).__name__,str(e)[:119],flush=True)
                if nfail>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(53)
            time.sleep(20)
if __name__=='__main__':collect()
