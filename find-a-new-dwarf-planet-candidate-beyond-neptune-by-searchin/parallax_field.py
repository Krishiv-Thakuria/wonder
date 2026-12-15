"""Identify foreground contributions to the ZTF multi-season trial fits."""
from parallax_omit import *
from reflex_inner import ephemeris
from season_identify import lookup
from types import SimpleNamespace
import requests,re
where=folder/'checks'
def fields(begin,end):
    for i in range(begin,end):
        w=folder/f'{i:03d}'
        if not (w/'fitted.csv').exists():continue
        a=pd.read_csv(w/'fitted.csv')
        d=pd.read_csv(w/'members.csv')
        for r in a[a.sep>10].sort_values('rms').itertuples():
            y=d[d.oid.isin(r.ids.split())].drop_duplicates('candid').sort_values('mjd')
            yield i,r,y
def estimate(y,label):
    p=ephemeris(label,y.mjd.to_numpy(),'I41',where)
    gap=AS*norm(vec(*p.T)-vec(y.ra,y.dec))
    return y.assign(body=label,jplra=p[:,0],jpldec=p[:,1],miss=gap)
def identification(raw):
    matches=[]
    for line in raw.splitlines():
        if line.startswith('#') or line.count('|')<9:continue
        q=[v.strip() for v in line.split('|')]
        if not re.fullmatch('[0-9]{4} [A-Z]{2}[0-9]*',q[1]):continue
        try:
            if float(q[7])<1.45:matches.append((float(q[7]),q[1]))
        except ValueError:continue
    return min(matches)[1] if matches else None
def run(begin,end):
    where.mkdir(exist_ok=True)
    errors=0
    for i,r,y in fields(begin,end):
        base=folder/f'{i:03d}'
        bodies=set()
        for row in y.groupby(y.mjd.astype(int)).head(1).itertuples():
            if (ROOT/'halt').exists() or (work/'stop').exists() or (where/'stop').exists():return
            path=base/(str(row.candid)+'.txt')
            cached=path.exists()
            v=SimpleNamespace(id=str(row.candid),ra=row.ra,dec=row.dec,mjd=row.mjd)
            try:
                name=identification(lookup(v,base,'I41'))
                print('check',i,r.trial,row.oid,name,flush=True)
                if not cached:time.sleep(74)
                if not name or name in bodies:continue
                bodies.add(name)
                p=where/f"{i}-{r.trial}-{name.replace(' ','')}.csv"
                if p.exists():continue
                z=estimate(y,name)
                print('match',i,r.trial,name,z[z.miss<2].miss.round(4).to_list(),flush=True)
                z.to_csv(p,index=False)
                errors=0
                time.sleep(25)
            except (ValueError,requests.RequestException,KeyError) as exc:
                print('issue',i,str(exc)[:140],flush=True)
                errors+=1
                if errors>=3 or getattr(getattr(exc,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(110)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--begin',type=int,default=0)
    p.add_argument('--end',type=int,default=62)
    a=p.parse_args()
    run(a.begin,a.end)
