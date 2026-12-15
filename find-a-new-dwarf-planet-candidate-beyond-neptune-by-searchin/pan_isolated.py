"""Restore the Pan-STARRS objects having exactly one reported exposure."""
from pan_pairs import *
from pan_lats import fields
from pan_fields import controls
import json
work=folder/'isolated'

def solo(i):
    x,y,r=fields()[i]
    return prepare(fetch(x,y,r,.054,0,1,1))
def request(ids):
    work.mkdir(exist_ok=True,parents=True)
    error=0
    for i in ids:
        if (ROOT/'halt').exists() or (work/'stop').exists():return
        if sum(f.stat().st_size for f in folder.rglob('*') if f.is_file())>297e6:return
        key=work/f'{i:03d}.json'
        if key.exists():continue
        try:
            print('field',i,fields()[i],flush=True)
            d=solo(i)
            stats=dict(tile=i,n=len(d),nights=d.mjd.astype(int).nunique())
            if i<len(controls) and len(d):
                z=truth(d,controls[i][0])
                stats.update(name=controls[i][0],nmatch=len(z),ndays=z.mjd.astype(int).nunique())
                print(z[['id','mjd','V','band','err','sep']].head(8).round(5).to_string(index=False))
            print(stats,flush=True)
            key.write_text(json.dumps(stats))
            error=0
        except Exception as e:
            error+=1
            print('error',type(e).__name__,str(e)[:150],flush=True)
            if error>=3 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(55+error*78)
def high_yield(top=26):
    from pan_search import out
    from pan_closer import where
    counts=[]
    for path in out.glob('???/stats.json'):
        i=int(path.parent.name)
        q=where/path.parent.name/'stats.json'
        if i<6 or not q.exists():continue
        a,b=json.loads(path.read_text()),json.loads(q.read_text())
        counts.append((a['refined']+b['refined'],i))
    return [i for n,i in sorted(counts,reverse=True)[:top]]
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('keys',type=int,nargs='*')
    p.add_argument('--top',type=int,default=0)
    a=p.parse_args()
    request(high_yield(a.top) if a.top else (a.keys or [3,5,4,2,1,0]))
