"""Look up the earlier dates of nearby fits without using the anchor in the lookup."""
from reflex_alias import *
from season_identify import lookup
from types import SimpleNamespace
def load(i):
    a=pd.read_csv(out/f'{i}-nearby.csv').sort_values(['nights','n','rms'],ascending=[False,False,True])
    r=a.iloc[0]
    d=pd.read_csv(out/f'{i}-measurements.csv')
    v=d[d.measurement_id.isin(list(map(int,r.ids.split())))].sort_values('utc').copy()
    return r,v
def run(minutes):
    end=time.monotonic()+minutes*60
    errors=0
    while True:
        for p in sorted(out.glob('*-nearby.csv')):
            if (ROOT/'halt').exists() or (out/'stop').exists():return
            i=int(p.stem.split('-')[0])
            if i in (3,5,21):continue
            r,v=load(i)
            if r.nights<3:continue
            v['gap']=abs(v.utc-r.epoch)
            q=v[v.gap>.55].sort_values('gap',ascending=False).drop_duplicates(subset=['visit'])
            for _,z in q.groupby(q.utc.astype(int)):
                y=z.iloc[0]
                target=SimpleNamespace(id='earlier-'+str(int(y.measurement_id)),mjd=y.utc,ra=y.ra,dec=y.dec)
                if (out/(target.id+'.txt')).exists():continue
                try:
                    t=lookup(target,out,'X05')
                    print(i,target.id,t.strip().splitlines()[-1][:140],flush=True)
                    errors=0
                except (ValueError,requests.RequestException) as e:
                    errors+=1
                    print(type(e).__name__,str(e)[:78],flush=True)
                    if errors>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
                time.sleep(41.+errors*45)
        if time.monotonic()>=end:return
        time.sleep(67)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    run(p.parse_args().minutes)
