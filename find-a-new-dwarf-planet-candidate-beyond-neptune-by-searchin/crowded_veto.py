"""Cross-identify candidate positions against fast known objects in SkyBoT."""
import time,argparse
import numpy as np,pandas as pd,requests
from crowded_confirmation import queue,out,ROOT,cosmos
from season_identify import hits,lookup

site=ROOT/'skybot'


def candidates():
    for band in ['gri','z']:
        path=out/(band+'-refit.csv')
        if not path.exists():continue
        d=pd.read_csv(path)
        if 'hold' not in d:continue
        w=d[d.hold<1].sort_values('n',ascending=False).drop_duplicates('path')
        if len(w):
            x=pd.read_csv(out/(band+'-six.csv')).set_index('id')
            for r in w.itertuples():
                yield 28,r.path,r,x.loc[r.ids.split()].reset_index()
    yield from others()


def others():
    tmp=[]
    for field in [56,28]:
        try:
            for key,r,d in queue(field):
                if r.hold>=1. or r.fast or getattr(r,'catalogMax',np.inf)<1:continue
                if field==28 and r.hold>.55 and r.rms>.12:continue
                tmp.append((field,key,r,d))
        except (FileNotFoundError,pd.errors.EmptyDataError):pass
    return sorted(tmp,key=lambda x:(x[0]!=56,x[2].hold,x[2].rms,x[1]))


def run(minutes,limit):
    site.mkdir(exist_ok=True)
    end=time.monotonic()+minutes*60
    tried=set()
    last=0.
    problems=0
    while True:
        w=list(candidates())
        table=[]
        todo=[]
        for field,key,r,d in w:
            found=hits(d,site)
            for match in found:table.append(dict(field=field,path=key,**match))
            if found:continue
            for row in d.sort_values(['flags','V']).itertuples():
                if row.id in tried or (site/(row.id+'.txt')).exists():continue
                todo.append((field,key,row))
                break
        if table:pd.DataFrame(table).to_csv(out/'skybot.csv',index=False)
        if (ROOT/'halt').exists() or len(tried)>=limit or time.monotonic()>end:break
        if not todo:
            time.sleep(60)
            continue
        field,key,row=todo[0]
        time.sleep(max(0,last+15-time.monotonic()))
        tried.add(row.id)
        try:
            lookup(row,site)
            problems=0
            z=hits(pd.DataFrame([row._asdict()]),site)
            print(field,key,row.id,z[:1],flush=True)
        except Exception as e:
            problems+=1
            print('unavailable',key,row.id,repr(e)[:100],flush=True)
            if isinstance(e,requests.HTTPError) and e.response.status_code in [401,403,429]:break
            if problems>=4:break
        last=time.monotonic()
    print('tested',len(w),'vetoed',len(set(x['path'] for x in table)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=int,default=0)
    p.add_argument('--limit',type=int,default=150)
    a=p.parse_args()
    run(a.minutes,a.limit)
