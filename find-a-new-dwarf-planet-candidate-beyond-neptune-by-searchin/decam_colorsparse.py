"""Repeat the multicolor search at less frequently observed pointings using NSC directly."""
from decam_colorfour import *
from survey_api import nsc,write
folder=work/'sparse'
def sql(r):
    s=adql(r)
    radius=1.26 if r.total>=300 else 1.92
    return s.replace('ext.nsc_dr2','nsc_dr2.object').replace(cone(r.ra,r.dec,radius,'ra','dec'),
        f'q3c_radial_query(ra,dec,{r.ra:.5f},{r.dec:.5f},{radius:.5f})')+' limit 45000'
def fields(ids):
    a=plan()
    errors=0
    for i in ids:
        if (ROOT/'halt').exists() or (work/'stop').exists() or (folder/'stop').exists():return
        p=folder/f'{i:03d}'
        p.mkdir(parents=True,exist_ok=True)
        f=p/'raw.csv.gz'
        if f.exists():continue
        print('request',i,flush=True)
        try:
            raw=nsc(sql(a.loc[i]),timeout=235)
            if not raw.startswith(b'id,ra,dec') or raw.count(b'\n')>=45000:raise ValueError(raw[:100])
            write(f,raw)
            print('rows',i,len(pd.read_csv(f)),flush=True)
            errors=0
        except (requests.RequestException,ValueError) as e:
            errors+=1
            print(type(e).__name__,str(e)[:130],flush=True)
            if errors>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(102+errors*105)
def search_all(minutes):
    folder.mkdir(exist_ok=True)
    lib=(pa.library(folder),build(folder))
    four=[(34,near(folder)),(54,years.build(folder))]
    ex=all_visits()
    a=plan()
    end=time.monotonic()+minutes*60
    while True:
        for f in sorted(folder.glob('???/raw.csv.gz')):
            if (ROOT/'halt').exists() or (work/'stop').exists() or (folder/'stop').exists():return
            w=f.parent
            if (w/'four.json').exists() or (w/'skip').exists():continue
            i=int(w.name)
            r=a.loc[i]
            b=pd.read_csv(f)
            if len(b)>4900 or len(b)<3:
                print('review manually',i,len(b),flush=True)
                (w/'skip').touch()
                continue
            try:
                process(i,ex,lib,source=(r,b),dest=folder)
                if not (w/'stats.json').exists():
                    (w/'skip').touch()
                    continue
                direct(pd.read_csv(w/'positions.csv.gz'),i,four,region=r,dest=folder)
            except (RuntimeError,ValueError) as exc:
                print('review manually',i,str(exc)[:160],flush=True)
                (w/'skip').touch()
        if time.monotonic()>end:return
        time.sleep(59)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ids',nargs='*',type=int)
    p.add_argument('--search',action='store_true')
    p.add_argument('--minutes',type=int,default=0)
    args=p.parse_args()
    if args.search:search_all(args.minutes)
    else:fields(args.ids)
