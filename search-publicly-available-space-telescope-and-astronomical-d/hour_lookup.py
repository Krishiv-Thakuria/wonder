"""Look for orbit predictions near the seven new hour-scale fields."""
from looksky import identify
from hour_report import select
from scan import analyze
from download import lightcurve
from field import target

NEW=[250958851,441357923,299551824,471015361,419448557,1469615674,151943470]


def lookup():
    for r in select().itertuples():
        if r.tic not in NEW:continue
        s=target(r.tic,r.sector)
        events=analyze(lightcurve(s['product']))['events']
        a=[e for e in events if e['sign']==-1 and abs(e['btjd']-r.btjd)<.5]
        t=max(a,key=lambda e:e['score'])['btjd'] if a else r.btjd
        print(r.tic,r.sector,t,len(a),flush=True)
        try:identify(r.tic,r.sector,t)
        except Exception as e:print(e)





def wider():
    for t,s,b in [(299551824,109,4339.80668671),(419448557,91,3777.70153301),
                  (151943470,94,3862.98947808)]:
        print(t,s,b,flush=True)
        identify(t,s,b,radius=.21,site='500')


if __name__=='__main__':
    lookup()
    wider()
