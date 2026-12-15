"""Test the Galactic plane in a contiguous strip of single-visit DECaPS2 objects."""
from decaps_single import *
import json
from requests import RequestException
strip=work/'strip'
def centers():
    # The first patch surrounds the timing pilot. Space successive cones by
    # roughly 1.5 radii along an approximate ecliptic-parallel line.
    for i in [0]+[k for j in range(1,11) for k in (j,-j)]:
        yield round(257.977+.255*i,6),round(-29.144-.023*i,6),.152
def retrieve(start,stop):
    ex=all_visits()
    strip.mkdir(exist_ok=True,parents=True)
    failures=0
    for i,z in enumerate(centers()):
        if not start<=i<stop:continue
        dest=strip/f'{i:03d}.csv.gz'
        if dest.exists():continue
        if any(p.exists() for p in (ROOT/'halt',work/'stop',strip/'stop')):return
        print('request',i,z,flush=True)
        try:
            b=load(z)
            if len(b):
                q=join(b,ex)
                ok=(abs(q.dt)<.2)&(q.sep<1.25)&(q['filter']==q.band)
                print('timed',i,len(q),sum(ok),q.loc[ok,'epochmean'].astype(int).nunique(),flush=True)
                q.to_csv(dest,index=False)
            failures=0
        except (ValueError,RequestException) as e:
            res=getattr(e,'response',None)
            print('issue',i,str(e)[:90],res.content[:170] if res is not None else '',flush=True)
            failures+=1
            if failures>=2 or getattr(res,'status_code',0) in [401,403,429]:return
        time.sleep(70+failures*70)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=17)
    a=p.parse_args()
    retrieve(a.start,a.stop)
