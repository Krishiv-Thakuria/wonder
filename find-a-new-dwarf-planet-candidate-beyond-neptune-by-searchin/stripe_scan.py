"""Collect Stripe 82 cones without relying on the asteroid flags."""
from stripe_best import *
from pathlib import Path
import time


def fields():
    # Deliberate controls in cadence-rich regions plus a regular low latitude strip.
    yield .2,0.,.35
    for ra,dec in [(322.38,-.56),(18.844,.079),(51.94,-.03),(32.59,.60),(356.95,-.01)]:
        yield ra,dec,.49
    for j in range(1,9):
        for h in (j,-j):
            yield round((.2+.88*h)%360,4),0.,.49
    for v in [-.76,.76]:
        for h in range(8):
            for j in [h,-1-h]:
                yield round((.64+.88*j)%360,4),v,.49
    for j in range(1,13):
        for h in (j,-j):
            yield round((322.38+.84*h)%360,4),-.56,.49
    for j in range(1,11):
        for h in (j,-j):
            yield round((18.844+.84*h)%360,4),.079,.49


def walk(start,end,cap):
    failed=0
    for i,(ra,dec,r) in enumerate(fields()):
        if i<start or i>=end:continue
        w=folder/f'{i:03d}'
        w.mkdir(exist_ok=True)
        if (w/'stats.json').exists():continue
        if (ROOT/'halt').exists() or (folder/'stop').exists():break
        size=sum(p.stat().st_size for p in folder.rglob('*') if p.is_file())
        if size>cap*1.e6:break
        t=time.monotonic()
        print('cone',i,ra,dec,r,flush=True)
        try:
            d=best(ra,dec,r)
            if len(d)>=49000:raise ValueError('truncated')
            x=prepare(d)
            stats=dict(tile=i,ra=ra,dec=dec,radius=r,rows=len(d),kept=len(x),slow=int(sum(x.v<8)),
                       runs=x.run.nunique(),days=x.mjd.astype(int).nunique())
            (w/'stats.json').write_text(json.dumps(stats))
            print(stats,round(time.monotonic()-t,1),flush=True)
            failed=0
        except (requests.RequestException,ValueError,KeyError) as exc:
            print('error',i,repr(exc)[:120],flush=True)
            failed+=1
            if failed>=3 or getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):break
            time.sleep(50)
        time.sleep(16)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--end',type=int,default=98)
    p.add_argument('--cap',type=float,default=140.)
    a=p.parse_args()
    walk(a.start,a.end,a.cap)
