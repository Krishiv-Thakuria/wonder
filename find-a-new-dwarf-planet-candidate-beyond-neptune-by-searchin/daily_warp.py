"""Cross-check the earlier survey near 2019 BX15 on warp images."""
from daily_bx_check import *
from ps1 import retrieve
def choose():
    w,b,z,g=base(name)
    a=footprints(g,w)
    a=a[a['filter'].isin(list('griz'))&(a.badflag==0)].copy()
    a['day']=a.mjd.astype(int)
    a['priority']=a.sigmax*.045+a['filter'].map(dict(i=.0,r=.08,g=.7,z=.35))
    a['order']=a.groupby('day').priority.rank(method='first')-1
    a=a.sort_values(['order','priority'])
    a.to_csv(w/'warps.csv',index=False)
    return w,a
def run(limit):
    w,a=choose()
    errors=0
    for r in a.head(limit).itertuples():
        if (ROOT/'halt').exists() or (w/'stop').exists():return
        if (w/r.shortname).exists():continue
        print(r.mjd,r.shortname,flush=True)
        try:
            p=retrieve(r,size=196,folder=w)
            print('bytes',p.stat().st_size,flush=True)
            errors=0
        except (ValueError,RequestException) as e:
            print(type(e).__name__,str(e)[:98],flush=True)
            errors+=1
            if errors>=2 or getattr(getattr(e,'response',None),'status_code',0) in (401,403,429):return
        time.sleep(31+errors*51)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--limit',type=int,default=28)
    run(p.parse_args().limit)
