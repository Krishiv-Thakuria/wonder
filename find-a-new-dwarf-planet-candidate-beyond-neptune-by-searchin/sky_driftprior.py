"""Ask SkyBoT for predicted field occupants at Q55, then check full sequences locally."""
from sky_driftfit import *
from season_identify import lookup
from types import SimpleNamespace

def run(minutes=145):
    s=drift/'skybot'
    s.mkdir(exist_ok=True)
    until=time.monotonic()+60*minutes
    bad=0
    while time.monotonic()<until and not stop():
        p=drift/'assessed.csv'
        if not p.exists():time.sleep(65);continue
        a=pd.read_csv(p)
        a=a[(a.worst.isna()|(a.worst>1.7))&(a.hmin<6.25)]
        for r in a.sort_values(['n','sig'],ascending=False).itertuples():
            if stop() or time.monotonic()>until:return
            tag=str(r.object_id)
            if (s/(tag+'.txt')).exists():continue
            q=SimpleNamespace(id=tag,mjd=round(r.mjd,4),ra=round(r.ra,3),dec=round(r.dec,3))
            try:
                reply=lookup(q,s,site)
                hit=[v for v in reply.splitlines() if v.count('|')>=8 and not v.startswith('#')]
                print(tag,len(hit),hit[0][:144] if hit else '',flush=True)
                bad=0
            except (requests.RequestException,ValueError) as err:
                print('request',type(err).__name__,str(err)[:80],flush=True)
                bad+=1
                if bad>=2 or getattr(getattr(err,'response',None),'status_code',0) in (401,403,429):return
            time.sleep(75+bad*100)
        time.sleep(65)
if __name__=='__main__':run()
