"""Check the closest mixed-path fits for foreground contamination."""
from decam_palprior import *
from parallax_field import identification,lookup,SimpleNamespace,ephemeris
from survey_api import ROOT
import time,requests
place=out/'pal'/'prior'
def gather(limit):
    d=data()
    s=pd.read_csv(archive/'seeds.csv').set_index('trial')
    a=pd.read_csv(archive/'gravity.csv')
    place.mkdir(exist_ok=True)
    seen=set()
    n=0
    errors=0
    for r in a.sort_values('rms').itertuples():
        x=d[d.uid.isin(list(map(int,s.loc[r.trial].ids.split())))|(d.name==r.id)]
        for row in x.sort_values('mjd').groupby('name').head(1).itertuples():
            if n>=limit or (ROOT/'halt').exists() or (out/'halt').exists():return
            if row.source in seen:continue
            seen.add(row.source)
            if row.code=='W84' and (out/'prior'/f'{int(row.uid)}-jpl.csv').exists():continue
            v=SimpleNamespace(id=row.source,ra=row.ra%360,dec=row.dec,mjd=row.mjd)
            n+=1
            try:
                new=not (place/(row.source+'.txt')).exists()
                t=lookup(v,place,row.code)
                label=identification(t)
                print(n,r.trial,row.name,label,flush=True)
                if new:time.sleep(32)
                if label:
                    p=place/(row.source+'.csv')
                    if p.exists():continue
                    u=d[(d.code==row.code)&(abs(d.mjd-row.mjd)<10)].sort_values('mjd')
                    times,ix=np.unique(u.mjd.to_numpy(),return_inverse=True)
                    pos=ephemeris(label,times,row.code,place)[ix]
                    err=AS*norm(vec(*pos.T)-vec(u.ra,u.dec))
                    print('matches',sum(err<1.5),np.round(err[err<1.5],3),flush=True)
                    u.assign(body=label,jplra=pos[:,0],jpldec=pos[:,1],miss=err).to_csv(p,index=False)
                    time.sleep(15)
                errors=0
            except (requests.RequestException,ValueError,KeyError) as e:
                print(str(e)[:120],flush=True)
                errors+=1
                if errors>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(110)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=16)
    gather(p.parse_args().limit)
