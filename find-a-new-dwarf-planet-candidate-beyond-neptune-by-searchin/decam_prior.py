"""Query each seed date and possible confirmation separately in SkyBoT."""
from decam_gravity import *
from season_identify import lookup
from types import SimpleNamespace
import requests
def check(trials):
    a=pd.read_csv(out/'seeds.csv.gz')
    raw=pd.read_csv(out/'measurements.csv',dtype={'code':str,'source':str})
    z=hits()
    folder=out/'prior'
    folder.mkdir(exist_ok=True)
    failures=0
    for j in trials:
        s,b,y=targets(j,a,raw,z)
        q=pd.concat([b,y.assign(code='W84',source=y.id)],ignore_index=True).sort_values('mjd')
        for r in q.groupby(q.mjd.astype(int)).head(1).itertuples():
            if (ROOT/'halt').exists() or (out/'halt').exists():return
            v=SimpleNamespace(mjd=r.mjd,code=r.code,ra=r.ra,dec=r.dec,id=str(r.source))
            if not v.id.replace('_','').isalnum():continue
            cached=(folder/(v.id+'.txt')).exists()
            try:
                t=lookup(v,folder,r.code)
                lines=[u[:150] for u in t.splitlines() if u.count('|')>8 and not u.startswith('#')]
                print(j,r.source,lines[:3] if lines else t[:25].strip(),flush=True)
                failures=0
                if not cached:time.sleep(37)
            except (ValueError,requests.RequestException) as e:
                print('issue',str(e)[:90],flush=True)
                failures+=1
                if failures>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(90)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('trials',nargs='+',type=int)
    check(p.parse_args().trials)
def jpl(uid,label):
    from reflex_inner import ephemeris
    a=pd.read_csv(out/'measurements.csv',dtype={'code':str,'source':str})
    x=a[a.uid==uid].sort_values('mjd').copy()
    assert x.code.nunique()==1
    folder=out/'prior'
    rd=ephemeris(label,x.mjd.values,x.code.iloc[0],folder)
    x['body']=label
    x['jplra'],x['jpldec']=rd.T
    x['miss']=AS*norm(vec(x.ra,x.dec)-vec(*rd.T))
    print(x[['name','mjd','miss']].round(5).to_string(index=False),flush=True)
    x.to_csv(folder/f'{uid}-jpl.csv',index=False)
