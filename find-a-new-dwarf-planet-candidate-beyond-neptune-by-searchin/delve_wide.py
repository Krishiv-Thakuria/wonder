"""Collect repeat-visit DELVE singles from a frozen exposure-only schedule."""
from delve_tracks import *
schedule=Path('measurements/delve-sky.csv')
survey=dest/'wide'
def plans():
    d=pd.read_csv(schedule)
    for r in d.itertuples():yield r.ra,r.dec,r.radius
def ready(i):return (survey/f'{i:03d}.json').exists()
def reader(i):
    q=sql(*list(plans())[i],condition())
    return filter_one(get(q))
def gather(last):
    err=0
    survey.mkdir(exist_ok=True,parents=True)
    for i,field in enumerate(plans()):
        if i>=last or (ROOT/'halt').exists() or (dest/'stop').exists() or (survey/'stop').exists():return
        if sum(p.stat().st_size for p in dest.rglob('*') if p.is_file())>165e6:return
        if ready(i):continue
        print('asking',i,field,flush=True)
        try:
            d=reader(i)
            stats=dict(i=i,n=len(d),night=d.mjd.astype(int).nunique(),after2019=sum(d.mjd>58849),exposures=d.expnum.nunique())
            print(stats,flush=True)
            (survey/f'{i:03d}.json').write_text(json.dumps(stats,default=int))
            err=0
        except Exception as e:
            print('problem',i,type(e).__name__,str(e)[:120],flush=True)
            err+=1
            if err>=3 or getattr(getattr(e,'response',None),'status_code',0) in [401,403,429]:return
        time.sleep(50+75*err)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--stop',type=int,default=60)
    p.add_argument('--process',type=float)
    a=p.parse_args()
    if a.process is None:gather(a.stop)
    else:go(a.process,survey/'links',reader,plans,ready)
