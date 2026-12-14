"""Repeat the missing fields from the first sweep with the chosen sizes."""
from fink_archive import run,path,cones,time,fetch

def gaps():
    for j,r in [(51,4320),(54,4320),(1,1800)]:
        xy=cones()[j]
        if path(*xy,r).exists():continue
        try:fetch(*xy,r)
        except Exception as e:
            print('unavailable',j,str(e)[:120])
            if getattr(getattr(e,'response',None),'status_code',None) in (429,403):break
        time.sleep(40)

if __name__=='__main__':gaps()
