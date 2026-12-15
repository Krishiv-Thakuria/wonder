"""Measure how many three-season paths reuse foreground DECam pairs."""
from decam_prior import *
import re
def order():
    a=pd.read_csv(out/'seeds.csv.gz')
    d=pd.read_csv(out/'input.csv.gz').set_index('uid')
    h=hits()
    n=Counter(map(int,' '.join(a.ids).split()))
    v=Counter(map(int,' '.join(a.loc[h[h.control==0].trial.unique()].ids).split()))
    d=d[d.origin=='NSC'].copy()
    d['uses']=d.index.map(lambda k:n.get(k,0))
    d['extra']=d.index.map(lambda k:v.get(k,0))
    d['priority']=d.uses+2000*d.extra
    return d.sort_values('priority',ascending=False)
def identify(count):
    from reflex_inner import ephemeris
    d=order()
    raw=pd.read_csv(out/'measurements.csv',dtype={'source':str})
    folder=out/'prior'
    folder.mkdir(exist_ok=True)
    failures=0
    for uid in list(dict.fromkeys([41929,46288,41920,81444]+d.index[:count].tolist())):
        if (ROOT/'halt').exists() or (out/'halt').exists():return
        p=folder/f'{uid}-jpl.csv'
        if p.exists():continue
        x=raw[raw.uid==uid].sort_values('mjd')
        a=x.iloc[0]
        v=SimpleNamespace(id=a.source,ra=a.ra%360,dec=a.dec,mjd=a.mjd)
        cached=(folder/(v.id+'.txt')).exists()
        try:
            t=lookup(v,folder,a.code)
            candidates=[]
            for row in t.splitlines():
                if row.startswith('#') or row.count('|')<9:continue
                r=[f.strip() for f in row.split('|')]
                if not re.fullmatch('[0-9]{4} [A-Z]{2}[0-9]*',r[1]):continue
                try:
                    if float(r[7])<1.3:candidates.append((float(r[7]),r[1]))
                except ValueError:continue
            print(uid,a.source,'close',candidates,flush=True)
            if not cached:time.sleep(35)
            if candidates:
                jpl(uid,min(candidates)[1])
                time.sleep(22)
            failures=0
        except (ValueError,requests.RequestException,KeyError) as e:
            print('issue',uid,str(e)[:100],flush=True)
            failures+=1
            if failures>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
            time.sleep(86)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--count',type=int,default=35)
    identify(p.parse_args().count)
